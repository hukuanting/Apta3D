
"""
10_rigorous_negative_pipeline.py - Rigorous Fragment-based Version

Logic:
1. Run fpocket on full protein to find centers.
2. Slice PDB within 15A cutoff (whole residues) for top 10 hard pockets.
3. Compute ESM-2 on FULL protein sequence (context-aware).
4. For each slice:
   a. Compute physical features (APBS, SASA, etc.) directly on the fragment.
   b. Map ESM-2 features from full protein to fragment.
   c. Save final integrated graph.
"""

import os
import sys
import pandas as pd
import torch
import numpy as np
import pickle
import shutil
import subprocess
from pathlib import Path
from tqdm import tqdm
from Bio.PDB import PDBParser, PDBIO, Select, NeighborSearch
import logging
from multiprocessing import Pool

# Setup Logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

# Add feature extraction modules
PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.append(str(PROJECT_ROOT / 'scripts' / 'feature_extraction'))

from calculate_electric import calculate_electrostatics
from calculate_hydrophobicity import calculate_hydrophobicity
from calculate_sas import run_freesasa
from calculate_hydrogenbond import process_pqr_file
from generate_esm_embeddings import extract_protein_sequence, load_esm2_model, generate_embedding

# --- Configuration ---
MIN_ALPHA_SPHERES = 20
MAX_NEGATIVES_PER_SAMPLE = 10
CUTOFF_RADIUS = 15.0 
APBS_EXE = str(PROJECT_ROOT / "APBS-3.0.0_Windows/bin/apbs.exe")

class ResidueSelect(Select):
    def __init__(self, allowed_res_ids):
        self.allowed = allowed_res_ids
    def accept_residue(self, residue):
        return (residue.get_parent().id, residue.id[1]) in self.allowed

def run_fpocket(pdb_path, output_root):
    pdb_path = Path(pdb_path).absolute()
    base_name = pdb_path.stem
    temp_dir = Path(f"temp_fp_{base_name}_{os.getpid()}")
    temp_dir.mkdir(exist_ok=True)
    try:
        shutil.copy(pdb_path, temp_dir / pdb_path.name)
        cmd = ["docker", "run", "--rm", "-v", f"{temp_dir.absolute()}:/data", "fpocket/fpocket", "fpocket", "-f", f"/data/{pdb_path.name}"]
        subprocess.run(cmd, capture_output=True, text=True, check=True)
        fp_out = temp_dir / f"{base_name}_out"
        if fp_out.exists():
            target = output_root / "fpocket_runs" / base_name
            if target.exists(): shutil.rmtree(target)
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(fp_out), str(target))
            return target
    except: pass
    finally:
        if temp_dir.exists(): shutil.rmtree(temp_dir)
    return None

def get_atom_features(atom, residue, electric, hydro, sasa, is_in_pocket, is_donor, is_acceptor):
    atom_types = ['C', 'N', 'O', 'S']
    atom_type_vec = [1 if atom.element == t else 0 for t in atom_types]
    atom_type_vec.append(1 if sum(atom_type_vec) == 0 else 0)
    aa_types = ['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR']
    resname = residue.get_resname().strip().upper()
    res_vec = [1 if resname == aa else 0 for aa in aa_types]
    res_vec.append(1 if sum(res_vec) == 0 else 0)
    return atom_type_vec + res_vec + [electric, hydro, sasa, float(is_in_pocket), float(is_donor), float(is_acceptor)]

def process_fragment_features(args):
    """Processes physical features for a single fragment PDB."""
    f_pdb, esm_emb, res_map, out_pt = args
    if out_pt.exists(): return None
    
    stem = f_pdb.stem
    inter_dir = f_pdb.parent / "intermediate" / stem
    inter_dir.mkdir(parents=True, exist_ok=True)
    for d in ['pqr', 'electric', 'hydro', 'sasa', 'hbond']: (inter_dir / d).mkdir(exist_ok=True)
    
    try:
        # 1. Physics (on fragment)
        if not calculate_electrostatics(f_pdb, inter_dir/'pqr', inter_dir/'electric', APBS_EXE): return f"APBS failed {stem}"
        elec_pdb = inter_dir/'electric'/f"{stem}_electric.pdb"
        pqr_file = inter_dir/'pqr'/f"{stem}.pqr"
        hydro_pdb = inter_dir/'hydro'/f"{stem}_hydro.pdb"
        calculate_hydrophobicity(f_pdb, hydro_pdb)
        sasa_pdb = inter_dir/'sasa'/f"{stem}_sasa.pdb"
        run_freesasa(f_pdb, sasa_pdb)
        if pqr_file.exists(): process_pqr_file(pqr_file, inter_dir/'hbond')
        hbond_pkl = inter_dir/'hbond'/f"{stem}_hbond.pkl"
        
        # 2. Map Features
        parser = PDBParser(QUIET=True)
        struct = parser.get_structure('f', str(f_pdb))
        map_atoms = lambda s: {(a.get_parent().id, a.name, a.get_parent().get_id()): a for a in s.get_atoms()}
        m_elec = map_atoms(parser.get_structure('e', str(elec_pdb)))
        m_hydro = map_atoms(parser.get_structure('h', str(hydro_pdb)))
        m_sasa = map_atoms(parser.get_structure('s', str(sasa_pdb)))
        
        donors, acceptors = set(), set()
        if hbond_pkl.exists():
            with open(hbond_pkl, 'rb') as hf:
                hb = pickle.load(hf)
                donors, acceptors = hb.get('donors', set()), hb.get('acceptors', set())

        nodes, coords = [], []
        for chain in struct[0]:
            for res in chain:
                if res.id[0] != ' ': continue
                # Map back to full protein sequence index for ESM-2
                full_seq_idx = res_map.get((chain.id, res.id[1]))
                r_emb = esm_emb[full_seq_idx].tolist() if (full_seq_idx is not None and full_seq_idx < len(esm_emb)) else [0.0]*640
                
                for atom in res:
                    key = (res.id, atom.name, res.get_id())
                    e = m_elec[key].get_bfactor() if key in m_elec else 0.0
                    h = m_hydro[key].get_bfactor() if key in m_hydro else 0.0
                    s = m_sasa[key].get_bfactor() if key in m_sasa else 0.0
                    feat = get_atom_features(atom, res, e, h, s, True, atom.get_serial_number() in donors, atom.get_serial_number() in acceptors)
                    nodes.append(feat + r_emb)
                    coords.append(atom.get_coord())
        
        torch.save({'x': torch.tensor(nodes, dtype=torch.float), 'pos': torch.tensor(coords, dtype=torch.float)}, out_pt)
    except Exception as e:
        return f"Error {stem}: {e}"
    return None

def main():
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--workers', type=int, default=16)
    parser.add_argument('--limit', type=int, default=None)
    args = parser.parse_args()

    queue_csv = "data/finetune/processed/negative_mining_queue.csv"
    output_root = Path("data/finetune/negatives/hard_negatives_v3")
    fragment_dir = output_root / "fragment_pdbs"
    final_dir = output_root / "final_graphs"
    for d in [fragment_dir, final_dir]: d.mkdir(parents=True, exist_ok=True)
    
    df = pd.read_csv(queue_csv)
    df = df[df['type'] != 'missing']
    unique_prots = df['protein_path'].unique()
    if args.limit: unique_prots = unique_prots[:args.limit]

    # 1. Run fpocket and ESM-2 (Global context)
    print(">>> Phase 1: Calculating Global Context (ESM-2 + fpocket)...", flush=True)
    device = 'cuda' if torch.cuda.is_available() else 'cpu'
    esm_model, _, batch_converter = load_esm2_model('esm2_t30_150M_UR50D', device=device)
    
    prot_info = {} # path -> {'esm': ..., 'res_map': ..., 'fp_dir': ...}
    parser = PDBParser(QUIET=True)
    
    for p_path in tqdm(unique_prots, desc="Global Context"):
        # ESM-2
        seq = extract_protein_sequence(p_path)
        emb = generate_embedding(esm_model, batch_converter, seq, device=device, repr_layer=30)
        # Chain/ResID to Sequence Index Map
        struct = parser.get_structure('p', p_path)
        res_map = {}
        idx = 0
        for chain in struct[0]:
            for res in chain:
                if res.id[0] == ' ':
                    res_map[(chain.id, res.id[1])] = idx
                    idx += 1
        # fpocket
        fp_dir = run_fpocket(p_path, output_root)
        prot_info[p_path] = {'esm': emb, 'res_map': res_map, 'fp_dir': fp_dir}

    # 2. Slice Fragments based on spatial exclusion
    print(f">>> Phase 2: Slicing Pockets (Cutoff={CUTOFF_RADIUS}A)...", flush=True)
    fragment_tasks = []
    io = PDBIO()
    
    for _, row in tqdm(df.iterrows(), total=len(df), desc="Slicing Pockets"):
        sample_id = row['sample_id']
        p_path = row['protein_path']
        interface_pdb = row['interface_pdb']
        info = prot_info.get(p_path)
        if not info or not info['fp_dir'] or interface_pdb == 'MISSING': continue
        
        # Center of Positive
        pos_atoms = list(parser.get_structure('pos', interface_pdb).get_atoms())
        pos_center = np.array([a.get_coord() for a in pos_atoms]).mean(axis=0)
        
        # Candidate Pockets
        p_dir = info['fp_dir'] / "pockets"
        if not p_dir.exists(): continue
        
        p_cands = []
        for p_file in p_dir.glob("pocket*_atm.pdb"):
            spheres = 0
            with open(p_file, 'r') as f:
                for line in f:
                    if "Number of alpha spheres" in line:
                        spheres = int(line.split(":")[-1].strip()); break
            if spheres < MIN_ALPHA_SPHERES: continue
            
            p_atoms = list(parser.get_structure('p', str(p_file)).get_atoms())
            p_center = np.array([a.get_coord() for a in p_atoms]).mean(axis=0)
            if np.linalg.norm(p_center - pos_center) > CUTOFF_RADIUS:
                p_cands.append({'file': p_file, 'center': p_center, 'spheres': spheres})
        
        p_cands = sorted(p_cands, key=lambda x: x['spheres'], reverse=True)[:MAX_NEGATIVES_PER_SAMPLE]
        
        # Perform Slicing (15A around pocket center)
        full_struct = parser.get_structure('full', p_path)
        ns = NeighborSearch(list(full_struct.get_atoms()))
        for idx, p in enumerate(p_cands):
            neighbors = ns.search(p['center'], 15.0, level='R')
            allowed = set([(r.get_parent().id, r.id[1]) for r in neighbors])
            
            f_pdb = fragment_dir / f"{sample_id}_neg_{idx}.pdb"
            io.set_structure(full_struct)
            io.save(str(f_pdb), ResidueSelect(allowed))
            
            fragment_tasks.append((f_pdb, info['esm'], info['res_map'], final_dir / f"{sample_id}_neg_{idx}.pt"))

    # 3. Parallel Fragment Physics (The time-consuming part)
    print(f">>> Phase 3: Calculating Fragment Physics with {args.workers} workers...", flush=True)
    with Pool(args.workers) as pool:
        for res in tqdm(pool.imap_unordered(process_fragment_features, fragment_tasks), total=len(fragment_tasks), desc="Final Graphs"):
            if res: logger.warning(res)

    logger.info("Rigorous consistent pipeline complete.")

if __name__ == "__main__":
    main()
