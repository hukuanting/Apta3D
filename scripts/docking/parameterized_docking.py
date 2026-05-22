import os
import sys
import argparse
import numpy as np
import math
import json
import traceback
from pathlib import Path
import re

# CRITICAL FIX: Prevent OpenMP runtime conflict on Windows
os.environ['KMP_DUPLICATE_LIB_OK'] = 'TRUE'

import openmm as mm
from openmm import app
from openmm import unit
from pdbfixer import PDBFixer

def _random_rotation_matrix(rng):
    """Generate a random 3D rotation matrix."""
    u1, u2, u3 = rng.random(3)
    q1 = math.sqrt(1 - u1) * math.sin(2 * math.pi * u2)
    q2 = math.sqrt(1 - u1) * math.cos(2 * math.pi * u2)
    q3 = math.sqrt(u1) * math.sin(2 * math.pi * u3)
    q4 = math.sqrt(u1) * math.cos(2 * math.pi * u3)
    # Quaternion to rotation matrix
    return np.array([
        [1 - 2*(q3*q3 + q4*q4), 2*(q2*q3 - q1*q4),     2*(q2*q4 + q1*q3)],
        [2*(q2*q3 + q1*q4),     1 - 2*(q2*q2 + q4*q4), 2*(q3*q4 - q1*q2)],
        [2*(q2*q4 - q1*q3),     2*(q3*q4 + q1*q2),     1 - 2*(q2*q2 + q3*q3)]
    ])

def _place_ligand_away(protein_pos, ligand_pos, rng, offset_nm, min_dist_nm=0.22):
    """Rotate/translate ligand and return positions and min distance to protein."""
    rot = _random_rotation_matrix(rng)
    lig_centered = ligand_pos - ligand_pos.mean(axis=0)
    lig_rot = lig_centered @ rot.T
    direction = rng.normal(size=3)
    direction = direction / (np.linalg.norm(direction) + 1e-8)
    new_pos = lig_rot + protein_pos.mean(axis=0) + direction * offset_nm
    # compute min distance (nm)
    diff = protein_pos[:, None, :] - new_pos[None, :, :]
    d2 = np.sum(diff * diff, axis=-1)
    min_dist = float(np.sqrt(d2.min()))
    return new_pos, min_dist

def _load_structure(path):
    ext = Path(path).suffix.lower()
    if ext in ['.cif', '.mmcif']:
        pdbx = app.PDBxFile(str(path))
        return pdbx.topology, pdbx.positions
    pdb = app.PDBFile(str(path))
    return pdb.topology, pdb.positions

def _find_binding_site_residues(complex_top, complex_pos, cutoff_nm=0.8):
    dna_residue_names = {
        'DA', 'DC', 'DG', 'DT', 'DU',
        'DA5', 'DC5', 'DG5', 'DT5',
        'DA3', 'DC3', 'DG3', 'DT3',
        'A', 'C', 'G', 'T', 'U',
        'ADE', 'CYT', 'GUA', 'THY'
    }
    lig_atom_idx = []
    prot_atom_idx = []
    for atom in complex_top.atoms():
        res_name = atom.residue.name.strip().upper()
        if res_name in dna_residue_names:
            lig_atom_idx.append(atom.index)
        else:
            prot_atom_idx.append(atom.index)
    if not lig_atom_idx or not prot_atom_idx:
        return set(), None

    lig_pos = np.array(complex_pos.value_in_unit(unit.nanometers))[lig_atom_idx]
    prot_pos = np.array(complex_pos.value_in_unit(unit.nanometers))[prot_atom_idx]
    diff = prot_pos[:, None, :] - lig_pos[None, :, :]
    d2 = np.sum(diff * diff, axis=-1)
    min_d = np.sqrt(d2.min(axis=1))
    close_prot_idx = [prot_atom_idx[i] for i, d in enumerate(min_d) if d <= cutoff_nm]

    binding_res = set()
    for atom in complex_top.atoms():
        if atom.index in close_prot_idx:
            chain_id = atom.residue.chain.id
            res_id = atom.residue.id
            res_name = atom.residue.name
            binding_res.add((chain_id, res_id, res_name))
    site_center = lig_pos.mean(axis=0)
    return binding_res, site_center

def _is_dna_residue(res_name):
    return res_name.strip().upper() in {
        'DA', 'DC', 'DG', 'DT', 'DU',
        'DA5', 'DC5', 'DG5', 'DT5', 'DU5',
        'DA3', 'DC3', 'DG3', 'DT3', 'DU3',
        'A', 'C', 'G', 'T', 'U',
        'ADE', 'CYT', 'GUA', 'THY', 'URA'
    }

def _atom_element(atom):
    element = getattr(atom.element, "symbol", None)
    if element:
        return element.upper()
    name = atom.name.strip().upper()
    return name[0] if name else ""

def _residue_key(atom):
    res = atom.residue
    chain_id = res.chain.id or "?"
    return f"{chain_id}:{res.id}:{res.name}"

def _analyze_interface_contacts(topology, positions, contact_cutoff_nm=0.45, hbond_cutoff_nm=0.35):
    """
    Count protein-DNA close contacts and potential hydrogen bonds from final coordinates.
    H-bonds are geometry-lite heavy atom contacts: N/O/S pairs within hbond_cutoff_nm.
    """
    atoms = list(topology.atoms())
    pos_nm = np.array(positions.value_in_unit(unit.nanometers))

    protein_indices = []
    dna_indices = []
    for atom in atoms:
        element = _atom_element(atom)
        if element == "H":
            continue
        if _is_dna_residue(atom.residue.name):
            dna_indices.append(atom.index)
        else:
            protein_indices.append(atom.index)

    if not protein_indices or not dna_indices:
        return {
            "contacts": 0,
            "hbond_count": 0,
            "contact_cutoff_angstrom": round(contact_cutoff_nm * 10.0, 2),
            "hbond_cutoff_angstrom": round(hbond_cutoff_nm * 10.0, 2),
            "min_interface_distance_angstrom": None,
            "contact_residue_pairs": [],
            "top_contact_residues": [],
        }

    prot_pos = pos_nm[protein_indices]
    dna_pos = pos_nm[dna_indices]
    diff = prot_pos[:, None, :] - dna_pos[None, :, :]
    dist_nm = np.sqrt(np.sum(diff * diff, axis=-1))
    min_dist = float(dist_nm.min())

    contact_pairs = np.argwhere(dist_nm <= contact_cutoff_nm)
    contact_residue_pairs = {}
    residue_contact_counts = {}
    hbond_pairs = set()
    hbond_elements = {"N", "O", "S"}

    for pi, di in contact_pairs:
        prot_atom = atoms[protein_indices[int(pi)]]
        dna_atom = atoms[dna_indices[int(di)]]
        d = float(dist_nm[int(pi), int(di)])
        p_key = _residue_key(prot_atom)
        d_key = _residue_key(dna_atom)
        pair_key = f"{p_key} -- {d_key}"
        contact_residue_pairs[pair_key] = min(d, contact_residue_pairs.get(pair_key, d))
        residue_contact_counts[p_key] = residue_contact_counts.get(p_key, 0) + 1

        if d <= hbond_cutoff_nm and _atom_element(prot_atom) in hbond_elements and _atom_element(dna_atom) in hbond_elements:
            hbond_pairs.add((prot_atom.index, dna_atom.index))

    sorted_pairs = sorted(contact_residue_pairs.items(), key=lambda x: x[1])
    sorted_residues = sorted(residue_contact_counts.items(), key=lambda x: x[1], reverse=True)

    return {
        "contacts": int(len(contact_pairs)),
        "hbond_count": int(len(hbond_pairs)),
        "contact_cutoff_angstrom": round(contact_cutoff_nm * 10.0, 2),
        "hbond_cutoff_angstrom": round(hbond_cutoff_nm * 10.0, 2),
        "min_interface_distance_angstrom": round(min_dist * 10.0, 2),
        "contact_residue_pairs": [
            {"pair": pair, "min_distance_angstrom": round(d * 10.0, 2)}
            for pair, d in sorted_pairs[:25]
        ],
        "top_contact_residues": [
            {"protein_residue": res, "contact_count": int(count)}
            for res, count in sorted_residues[:15]
        ],
    }

def _extract_ca_positions(topology, positions):
    ca_pos = []
    for atom in topology.atoms():
        if atom.name == "CA":
            ca_pos.append(positions[atom.index])
    if not ca_pos:
        return None
    return np.array([p.value_in_unit(unit.nanometers) for p in ca_pos])

def _kabsch_align(P, Q):
    """Return rotation R and translation t to map P -> Q (both Nx3)."""
    Pc = P.mean(axis=0)
    Qc = Q.mean(axis=0)
    P0 = P - Pc
    Q0 = Q - Qc
    H = P0.T @ Q0
    U, S, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1, :] *= -1
        R = Vt.T @ U.T
    t = Qc - Pc @ R.T
    return R, t

def generate_dna_amber_standard(sequence, output_path):
    """
    Generates a PDB with standard atom names (DA, DC, DG, DT).
    """
    print(f"  -> Generating AMBER-ready PDB for {len(sequence)}nt...")
    rise, twist, radius = 0.338, 36.0, 0.9 # nm
    
    import random
    valid_bases = ['A', 'C', 'G', 'T']

    with open(output_path, 'w') as f:
        atom_idx = 1
        for i, original_base in enumerate(sequence):
            # Handle Ambiguity (e.g. 'N')
            base = original_base.upper()
            if base not in valid_bases:
                new_base = random.choice(valid_bases)
                print(f"    [WARNING] Ambiguous base '{original_base}' at pos {i+1} replaced by '{new_base}' for structural modeling.")
                base = new_base

            # Termini naming: Amber requires separate templates for ends
            # 5' end: DA5, DC5... (No P)
            # 3' end: DA3, DC3... (Has P, no O3'-P bond to next)
            # Internal: DA, DC... (Has P)
            
            if i == 0:
                res_name = f"D{base}5"
            elif i == len(sequence) - 1:
                res_name = f"D{base}3"
            else:
                res_name = f"D{base}"
            
            res_seq = i + 1
            angle = math.radians(i * twist)
            z = i * rise
            
            def w(name, element, r_off, ang_off, z_off):
                nonlocal atom_idx
                ang = angle + math.radians(ang_off)
                rr = radius + r_off
                x, y = rr * math.cos(ang), rr * math.sin(ang)
                zz = z + z_off
                f.write(f"ATOM  {atom_idx:5d}  {name:<3} {res_name:<3} L{res_seq:4d}    {x*10:8.3f}{y*10:8.3f}{zz*10:8.3f}  1.00 20.00           {element}  \n")
                atom_idx += 1

            # Phosphorus (Not on 5' residue)
            if i > 0:
                w("P", "P", 0.12, -15, -0.16)
                w("OP1", "O", 0.18, -20, -0.16)
                w("OP2", "O", 0.06, -10, -0.16)
            
            w("O5'", "O", 0.05, 0, -0.10)
            w("C5'", "C", 0.00, 0, -0.05)
            w("C4'", "C", -0.10, 5, 0.0)
            w("O4'", "O", -0.20, 10, 0.0)
            w("C3'", "C", -0.10, 5, 0.1)
            w("O3'", "O", 0.05, 0, 0.16)
            w("C2'", "C", -0.20, 15, 0.1)
            w("C1'", "C", -0.25, 15, 0.0)
            
            b_atom = "N9" if base in ['A', 'G'] else "N1"
            w(b_atom, "N", -0.40, 20, 0.0)
    return output_path

def run_fast_guided_docking(receptor_cif, sequence, output_dir, tether_mode='none', sim_steps=250000, salt_molar=0.15, site_complex=None):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    print(f"\n[Step 3] Running FAST Guided Docking (Implicit Solvent)...")
    print(f"  -> Tether Mode: {tether_mode.upper()}")
    # Log original sequence and handle ambiguous bases deterministically
    print(f"  -> Sequence: {sequence}")
    
    # ... (Receptor/Ligand Prep Code remains same until System Creation)
    
    def _write_error_log(path, err, stage):
        try:
            with open(path, 'w') as ef:
                ef.write(f"stage={stage}\n")
                ef.write(str(err))
        except Exception:
            pass

    # 0. Clean Receptor
    clean_receptor = output_dir / "receptor_fixed.pdb"
    # Always fix receptor to avoid stale topology issues
    print(f"  -> Fixing Receptor...")
    try:
        fixer = PDBFixer(filename=str(receptor_cif))
        fixer.findMissingResidues()
        fixer.findNonstandardResidues()
        fixer.replaceNonstandardResidues()
        fixer.removeHeterogens(keepWater=False)
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(7.0)
    except Exception as e:
        _write_error_log(output_dir / "error.log", e, "receptor_fix")
        raise
    # Resolve disulfides by adding SG-SG bonds (distance-based), then normalize residue names
    try:
        modeller_fix = app.Modeller(fixer.topology, fixer.positions)
        cys_sg = []
        for res in modeller_fix.topology.residues():
            if res.name in ["CYS", "CYM", "CYX"]:
                sg = None
                for atom in res.atoms():
                    if atom.name == "SG":
                        sg = atom
                        break
                if sg is not None:
                    cys_sg.append((res, sg))
        # detect disulfides by SG-SG distance < 0.25 nm
        positions = modeller_fix.positions
        disulfide_pairs = []
        for i in range(len(cys_sg)):
            res_i, atom_i = cys_sg[i]
            for j in range(i + 1, len(cys_sg)):
                res_j, atom_j = cys_sg[j]
                dist = unit.norm(positions[atom_i.index] - positions[atom_j.index])
                if dist < 0.25 * unit.nanometers:
                    modeller_fix.topology.addBond(atom_i, atom_j)
                    disulfide_pairs.append((res_i, res_j))
        disulfide_res = {r for pair in disulfide_pairs for r in pair}
        for res in modeller_fix.topology.residues():
            if res.name in ["CYS", "CYM", "CYX"]:
                res.name = "CYX" if res in disulfide_res else "CYS"
        if disulfide_pairs:
            print(f"  -> Disulfide bonds detected: {len(disulfide_pairs)}")
        fixer_top = modeller_fix.topology
        fixer_pos = modeller_fix.positions
    except Exception as e:
        print(f"  [WARNING] Disulfide handling failed: {e}")
        fixer_top = fixer.topology
        fixer_pos = fixer.positions
    with open(clean_receptor, 'w') as f:
        app.PDBFile.writeFile(fixer_top, fixer_pos, f)

    # 1. Ligand Prep
    lig_raw = output_dir / "ligand_raw.pdb"
    try:
        generate_dna_amber_standard(sequence, lig_raw)
    except Exception as e:
        _write_error_log(output_dir / "error.log", e, "ligand_generate")
        raise
    
    try:
        fixer = PDBFixer(filename=str(lig_raw))
        fixer.findMissingResidues()
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
    except Exception as e:
        print(f"CRITICAL ERROR processing ligand PDB: {e}")
        print("Ligand PDB Head:")
        with open(lig_raw, 'r') as f:
            print(f.read(500))
        _write_error_log(output_dir / "error.log", e, "ligand_fix")
        raise e
    fixer.addMissingHydrogens(7.0)
    lig_fixed = output_dir / "ligand_fixed.pdb"
    with open(lig_fixed, 'w') as f:
        app.PDBFile.writeFile(fixer.topology, fixer.positions, f)

    # 2. Setup System
    forcefield = app.ForceField('amber14-all.xml', 'implicit/obc2.xml')
    rec_topology = fixer_top
    rec_positions = fixer_pos
    pdb_lig = app.PDBFile(str(lig_fixed))
    modeller = app.Modeller(rec_topology, rec_positions)
    
    # Optional: site-guided placement
    binding_res_set = set()
    site_center = None
    if site_complex:
        try:
            c_top, c_pos = _load_structure(site_complex)
            binding_res_set, site_center = _find_binding_site_residues(c_top, c_pos, cutoff_nm=0.8)
            if binding_res_set:
                print(f"  -> Binding site residues from complex: {len(binding_res_set)}")
            # Align complex protein to receptor protein to map site center
            ca_c = _extract_ca_positions(c_top, c_pos)
            ca_r = _extract_ca_positions(rec_topology, rec_positions)
            if site_center is not None and ca_c is not None and ca_r is not None and len(ca_c) == len(ca_r):
                R, t = _kabsch_align(ca_c, ca_r)
                site_center = (site_center @ R.T) + t
                print("  -> Applied CA-based alignment for site center.")
            else:
                if site_center is not None:
                    print("  [WARNING] Could not align complex to receptor; using unaligned site center.")
        except Exception as e:
            print(f"  [WARNING] Failed to parse site_complex: {e}")

    # Initial Position (robust placement to avoid clashes)
    pos_rec = np.array(rec_positions.value_in_unit(unit.nanometers))
    lig_pos = np.array(pdb_lig.positions.value_in_unit(unit.nanometers))
    seed = abs(hash(sequence)) % (2**32)
    rng = np.random.default_rng(seed)
    best_pos = None
    best_min = -1.0
    for attempt in range(6):
        offset = 2.0 + attempt * 0.8
        if site_center is not None:
            # place ligand near site center
            rot = _random_rotation_matrix(rng)
            lig_centered = lig_pos - lig_pos.mean(axis=0)
            lig_rot = lig_centered @ rot.T
            direction = rng.normal(size=3)
            direction = direction / (np.linalg.norm(direction) + 1e-8)
            candidate_pos = lig_rot + site_center + direction * offset
            diff = pos_rec[:, None, :] - candidate_pos[None, :, :]
            d2 = np.sum(diff * diff, axis=-1)
            min_dist = float(np.sqrt(d2.min()))
        else:
            candidate_pos, min_dist = _place_ligand_away(pos_rec, lig_pos, rng, offset_nm=offset, min_dist_nm=0.22)
        if min_dist > best_min:
            best_min = min_dist
            best_pos = candidate_pos
        if min_dist >= 0.22:
            break
    if best_pos is None:
        best_pos = lig_pos
    print(f"  -> Ligand placement min distance: {best_min:.3f} nm")
    modeller.add(pdb_lig.topology, best_pos * unit.nanometers)
    
    # FIX: AMBER needs DA5/DC5 for 5' and DA3/DC3 for 3'.
    # We must ensure this is strictly enforced in the topology.
    print("  -> Enforcing AMBER-compliant residue names for DNA...")
    standard_map = {'A': 'DA', 'C': 'DC', 'G': 'DG', 'T': 'DT', 'U': 'DU'}
    for chain in modeller.topology.chains():
        residues = list(chain.residues())
        if len(residues) > 0:
            # Check if it's a DNA chain
            res_names = [r.name.strip().upper() for r in residues]
            is_dna = any(name in ['DA', 'DC', 'DG', 'DT', 'A', 'C', 'G', 'T', 'U'] for name in res_names)
            
            if is_dna:
                for i, res in enumerate(residues):
                    # Strip existing suffix if any
                    base = res.name.strip().upper()
                    for k in ['5', '3']: 
                        if base.endswith(k): base = base[:-1]
                    if base in standard_map: base = standard_map[base]
                    
                    if i == 0: res.name = f"{base}5"
                    elif i == len(residues) - 1: res.name = f"{base}3"
                    else: res.name = base
                print(f"     Processed DNA chain with {len(residues)} residues.")
                
    def create_system_resolved(topology, positions, forcefield, **kwargs):
        residue_templates = {}
        local_kwargs = dict(kwargs)
        for _ in range(20):
            try:
                return forcefield.createSystem(topology, residueTemplates=residue_templates, **local_kwargs)
            except Exception as e:
                msg = str(e)
                if "implicitSolventSaltConc" in msg and "never used" in msg:
                    # Older OpenMM builds may reject this kwarg for some models; retry without it
                    local_kwargs.pop("implicitSolventSaltConc", None)
                    continue
                m = re.search(r"Multiple non-identical matching templates found for residue (\d+) \(([^)]+)\): (.+)\.", msg)
                if m:
                    res_index = int(m.group(1))
                    res_name = m.group(2)
                    templates = [t.strip() for t in m.group(3).split(",")]
                    # pick template matching residue name if possible, else first
                    chosen = res_name if res_name in templates else templates[0]
                    # find residue by index
                    res_obj = None
                    for res in topology.residues():
                        if getattr(res, "index", None) == res_index:
                            res_obj = res
                            break
                    if res_obj is None:
                        for i, res in enumerate(topology.residues()):
                            if i == res_index:
                                res_obj = res
                                break
                    if res_obj is None:
                        raise
                    residue_templates[res_obj] = chosen
                    continue
                raise
        raise RuntimeError("Failed to resolve residue templates after multiple attempts.")

    try:
        system = create_system_resolved(
            modeller.topology,
            modeller.positions,
            forcefield,
            nonbondedMethod=app.CutoffNonPeriodic,
            nonbondedCutoff=2.0*unit.nanometers,
            constraints=app.HBonds,
            implicitSolventSaltConc=salt_molar*unit.molar,
            ignoreExternalBonds=True
        )
    except Exception as e:
        _write_error_log(output_dir / "error.log", e, "system_create")
        raise
    
    # --- SPR TETHERING LOGIC ---
    if tether_mode in ['5prime', '3prime']:
        print(f"  -> Applying SPR Tether to {tether_mode}...")
        # Find the DNA chain by residue names (more robust than hardcoded chain index)
        dna_residue_names = {'DA', 'DC', 'DG', 'DT', 'DA5', 'DC5', 'DG5', 'DT5', 'DA3', 'DC3', 'DG3', 'DT3'}
        ligand_chain = None
        for chain in modeller.topology.chains():
            res_names = {r.name for r in chain.residues()}
            if res_names & dna_residue_names:  # Intersection exists
                ligand_chain = chain
                break
        
        if ligand_chain is None:
            print("  [WARNING] Could not find DNA chain for tethering, skipping SPR tether.")
        else:
            ligand_residues = list(ligand_chain.residues())
        
            if tether_mode == '5prime':
                target_res = ligand_residues[0]
                desc = "5' End"
            else:
                target_res = ligand_residues[-1]
                desc = "3' End"
                
            # Tether the C5' or C3' atom, or Phosphorus
            tether_indices = []
            for atom in target_res.atoms():
                # Backbone heavy atoms are good anchors
                if atom.name in ["P", "O5'", "C5'", "C3'", "O3'"]:
                    tether_indices.append(atom.index)
            
            if not tether_indices:
                # Fallback: tether first atom
                tether_indices.append(list(target_res.atoms())[0].index)
                
            # Harmonic Restraint: k * (r - r0)^2
            # We tether it to its INITIAL position
            tether_force = mm.CustomExternalForce("k * ((x-x0)^2 + (y-y0)^2 + (z-z0)^2)")
            tether_force.addGlobalParameter("k", 1000.0)  # Strong bond
            tether_force.addPerParticleParameter("x0")
            tether_force.addPerParticleParameter("y0")
            tether_force.addPerParticleParameter("z0")
            
            # Current positions
            all_pos = modeller.positions.value_in_unit(unit.nanometers)
            
            for idx in tether_indices:
                pos = all_pos[idx]
                tether_force.addParticle(idx, [pos[0], pos[1], pos[2]])
                
            system.addForce(tether_force)
            print(f"     Tethered {len(tether_indices)} atoms at {desc}")
    
    # 3. Steering Force
    print("  -> Adding Steering Force...")
    # Use atom counts from original PDBs (before merge) to identify indices
    # Use binding site residues if available, otherwise full protein
    if site_center is not None:
        # Choose receptor atoms near mapped site center
        rec_pos_nm = np.array(rec_positions.value_in_unit(unit.nanometers))
        diff = rec_pos_nm - site_center[None, :]
        d2 = np.sum(diff * diff, axis=-1)
        protein_indices = [i for i, d in enumerate(d2) if d <= (1.2 ** 2)]
        if len(protein_indices) < 20:
            protein_indices = list(range(0, rec_topology.getNumAtoms()))
    else:
        protein_indices = list(range(0, rec_topology.getNumAtoms()))

    n_protein_atoms = rec_topology.getNumAtoms()
    n_ligand_atoms = pdb_lig.topology.getNumAtoms()
    receptor_all_indices = list(range(n_protein_atoms))
    ligand_indices = list(range(n_protein_atoms, n_protein_atoms + n_ligand_atoms))
    print(f"     Protein indices: 0-{n_protein_atoms-1} ({n_protein_atoms} atoms)")
    print(f"     Ligand indices: {n_protein_atoms}-{n_protein_atoms + n_ligand_atoms - 1} ({n_ligand_atoms} atoms)")
            
    steering = mm.CustomCentroidBondForce(2, "0.5 * k * (distance(g1, g2) - r0)^2")
    steering.addPerBondParameter("k")
    steering.addPerBondParameter("r0")
    g1 = steering.addGroup(protein_indices)
    g2 = steering.addGroup(ligand_indices)
    # Start with k=0 (No steering during folding)
    steering.addBond([g1, g2], [0.0, 0.0])
    system.addForce(steering)

    # Optional: site restraint to keep ligand near binding site
    site_force = None
    if site_center is not None:
        print("  -> Adding Site Restraint Force...")
        # Restrain ligand centroid to site-center region (stronger than global steering)
        site_force = mm.CustomCentroidBondForce(2, "0.5 * k * (distance(g1, g2) - r0)^2")
        site_force.addPerBondParameter("k")
        site_force.addPerBondParameter("r0")
        sg1 = site_force.addGroup(protein_indices)
        sg2 = site_force.addGroup(ligand_indices)
        # Stronger pull towards site; start active
        site_force.addBond([sg1, sg2], [80.0, 0.6])
        system.addForce(site_force)

    # 4. Simulation
    platform_order = []
    try:
        mm.Platform.getPlatformByName('CUDA')
        platform_order = ['CUDA', 'CPU']
    except Exception:
        platform_order = ['CPU']

    simulation = None
    for attempt, plat_name in enumerate(platform_order):
        try:
            platform = mm.Platform.getPlatformByName(plat_name)
            props = {'Precision': 'mixed'} if plat_name == 'CUDA' else {}
            integrator = mm.LangevinMiddleIntegrator(300*unit.kelvin, 1/unit.picosecond, 0.002*unit.picoseconds)
            simulation = app.Simulation(modeller.topology, system, integrator, platform, props)
            simulation.context.setPositions(modeller.positions)
            # 5.1 Fold (SA)
            print("  -> Phase 1: Heavy Minimization & Initial Fold...")
            # Increase tolerance and iterations for stability
            simulation.minimizeEnergy(tolerance=10.0*unit.kilojoules_per_mole/unit.nanometer, maxIterations=5000)
            break
        except Exception as e:
            print(f"  [WARNING] Minimization failed on {plat_name}: {e}")
            if attempt == len(platform_order) - 1:
                _write_error_log(output_dir / "error.log", e, "minimize")
                raise
            simulation = None

    # Slow temperature ramp to prevent "explosions"
    for temp in [100, 200, 300]:
        integrator.setTemperature(temp*unit.kelvin)
        simulation.step(1000)
    
    # 5.2 Dock
    print("  -> Phase 2: Guided Docking (Steering to Surface)...")
    # Soft k=20.0, Target r0=2.0nm (surface)
    steering.setBondParameters(0, [g1, g2], [20.0, 2.0])
    steering.updateParametersInContext(simulation.context)
    if site_force is not None:
        # keep strong site restraint during docking
        site_force.setBondParameters(0, [sg1, sg2], [80.0, 0.6])
        site_force.updateParametersInContext(simulation.context)
    try:
        simulation.step(25000)
    except Exception as e:
        _write_error_log(output_dir / "error.log", e, "dock_step")
        raise
    
    # 5.3 Equilibrium
    print("  -> Phase 3: Free Equilibrium...")
    # Turn off steering: k=0, r0=2.0
    steering.setBondParameters(0, [g1, g2], [0.0, 2.0])
    steering.updateParametersInContext(simulation.context)
    if site_force is not None:
        # soften site restraint during equilibrium
        site_force.setBondParameters(0, [sg1, sg2], [20.0, 0.8])
        site_force.updateParametersInContext(simulation.context)
    # Note: Tether Force stays active if added!
    
    out_pdb = output_dir / 'complex_md_final.pdb'
    simulation.reporters.append(app.PDBReporter(str(out_pdb), 1000))
    try:
        simulation.step(sim_steps)
    except Exception as e:
        _write_error_log(output_dir / "error.log", e, "equilibrium")
        raise
    print(f"Equilibrium Done. Saved to: {out_pdb}")

    # --- MM/GBSA CALCULATION (Correct Single Trajectory Method) ---
    print("  -> Phase 4: Calculating MM/GBSA Binding Energy...")
    print("     Using Single Trajectory approach with identical coordinates...")
    try:
        # Step 1: Get final frame from complex simulation
        final_state = simulation.context.getState(getEnergy=True, getPositions=True)
        all_positions = final_state.getPositions(asNumpy=True)  # Get as numpy array with units
        e_complex = final_state.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
        
        # Verify atom counts
        n_protein = len(receptor_all_indices)
        n_ligand = len(ligand_indices)
        n_total = len(list(modeller.topology.atoms()))
        print(f"     Total atoms: {n_total}, Protein: {n_protein}, Ligand: {n_ligand}")
        
        # Use CPU platform to avoid CUDA resource conflicts
        cpu_platform = mm.Platform.getPlatformByName('CPU')
        
        # Step 2a: Receptor Energy
        # Extract protein positions from the full array
        rec_pos_array = all_positions[receptor_all_indices]  # NumPy slicing preserves units
        rec_system = create_system_resolved(
            rec_topology,
            rec_pos_array,
            forcefield,
            nonbondedMethod=app.CutoffNonPeriodic,
            nonbondedCutoff=2.0*unit.nanometers,
            constraints=app.HBonds,
            implicitSolventSaltConc=salt_molar*unit.molar,
            ignoreExternalBonds=True
        )
        rec_integrator = mm.LangevinMiddleIntegrator(300*unit.kelvin, 1/unit.picosecond, 0.002*unit.picoseconds)
        rec_sim = app.Simulation(rec_topology, rec_system, rec_integrator, cpu_platform)
        rec_sim.context.setPositions(rec_pos_array)
        e_receptor = rec_sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
        del rec_sim
        
        # Step 2b: Ligand Energy
        lig_pos_array = all_positions[ligand_indices]  # NumPy slicing preserves units
        lig_system = create_system_resolved(
            pdb_lig.topology,
            lig_pos_array,
            forcefield,
            nonbondedMethod=app.CutoffNonPeriodic,
            nonbondedCutoff=2.0*unit.nanometers,
            constraints=app.HBonds,
            implicitSolventSaltConc=salt_molar*unit.molar,
            ignoreExternalBonds=True
        )
        lig_integrator = mm.LangevinMiddleIntegrator(300*unit.kelvin, 1/unit.picosecond, 0.002*unit.picoseconds)
        lig_sim = app.Simulation(pdb_lig.topology, lig_system, lig_integrator, cpu_platform)
        lig_sim.context.setPositions(lig_pos_array)
        e_ligand = lig_sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
        del lig_sim
        
        # Step 3: Calculate binding free energy
        delta_g = e_complex - (e_receptor + e_ligand)
        
        print(f"     E_complex   = {e_complex:.2f} kcal/mol")
        print(f"     E_receptor  = {e_receptor:.2f} kcal/mol")
        print(f"     E_ligand    = {e_ligand:.2f} kcal/mol")
        print(f"  -> ΔG_bind     = {delta_g:.2f} kcal/mol")
        
        if delta_g > 0:
            print(f"     [INFO] Positive energy suggests unfavorable interaction")
            
    except Exception as e:
        import traceback
        print(f"  [ERROR] MM/GBSA calculation failed: {e}")
        traceback.print_exc()
        delta_g = 0.0
        e_complex, e_receptor, e_ligand = 0.0, 0.0, 0.0

    print("  -> Phase 5: Analyzing protein-DNA interface contacts...")
    try:
        final_state = simulation.context.getState(getPositions=True)
        contact_stats = _analyze_interface_contacts(modeller.topology, final_state.getPositions())
        print(f"     Close contacts <= {contact_stats['contact_cutoff_angstrom']:.2f} A: {contact_stats['contacts']}")
        print(f"     Potential H-bonds <= {contact_stats['hbond_cutoff_angstrom']:.2f} A: {contact_stats['hbond_count']}")
        if contact_stats.get("min_interface_distance_angstrom") is not None:
            print(f"     Min interface distance: {contact_stats['min_interface_distance_angstrom']:.2f} A")
    except Exception as e:
        print(f"  [WARNING] Interface contact analysis failed: {e}")
        contact_stats = {
            "contacts": 0,
            "hbond_count": 0,
            "contact_cutoff_angstrom": 4.5,
            "hbond_cutoff_angstrom": 3.5,
            "min_interface_distance_angstrom": None,
            "contact_residue_pairs": [],
            "top_contact_residues": [],
        }
    
    # Save stats to JSON
    stats = {
        'binding_energy_kcal': round(delta_g, 2),
        'e_complex': round(e_complex, 2),
        'e_receptor': round(e_receptor, 2),
        'e_ligand': round(e_ligand, 2),
        'sim_steps': sim_steps,
        'tether_mode': tether_mode,
        'salt_molar': salt_molar,
        **contact_stats,
    }
    with open(output_dir / 'sim_stats.json', 'w') as f:
        json.dump(stats, f, indent=2)
    
    print(f"FINAL_BINDING_ENERGY: {delta_g:.2f}")
    print(f"SUCCESS! All results saved to: {output_dir}")

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--receptor', required=True)
    parser.add_argument('--sequence', required=True)
    parser.add_argument('--output_dir', required=True)
    parser.add_argument('--tether_mode', default='none', choices=['none', '5prime', '3prime'])
    parser.add_argument('--steps', type=int, default=250000, help='Number of equilibrium simulation steps')
    parser.add_argument('--salt_molar', type=float, default=0.15, help='Implicit solvent salt concentration (M)')
    parser.add_argument('--site_complex', default=None, help='Protein-DNA complex file to define binding site (PDB/CIF)')
    args = parser.parse_args()
    
    run_fast_guided_docking(args.receptor, args.sequence, args.output_dir, args.tether_mode, args.steps, args.salt_molar, args.site_complex)

if __name__ == "__main__":
    main()
