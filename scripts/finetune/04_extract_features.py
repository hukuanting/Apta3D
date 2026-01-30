
"""
02_extract_features.py

提取 Finetune 資料集的特徵。
參考 scripts/feature_extraction/04_features.py 的邏輯。

輸入:
  - data/finetune/processed/interfaces/*.pdb

輸出:
  - data/finetune/processed/features/graphs/*.pt

特徵:
  - Atom Type, Residue Type
  - Electrostatics (APBS)
  - Hydrophobicity
  - SASA
  - Hydrogen Bond Potential
  - Pocket (使用 detect_pockets 進行幾何檢測)
"""

import os
import sys
import argparse
import logging
import torch
import numpy as np
import pickle
from pathlib import Path
from multiprocessing import Pool
from tqdm import tqdm
from Bio.PDB import PDBParser
import warnings

# Suppress warnings
warnings.filterwarnings('ignore')

# Setup logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

# Add feature extraction modules to path
# Project root is ../../
PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
FEATURE_LIB_PATH = PROJECT_ROOT / 'scripts' / 'feature_extraction'
sys.path.append(str(FEATURE_LIB_PATH))

try:
    from calculate_electric import calculate_electrostatics
    from calculate_hydrophobicity import calculate_hydrophobicity
    from calculate_sas import run_freesasa
    from calculate_pocket import detect_pockets
    from calculate_hydrogenbond import identify_hbond_features, process_pqr_file
except ImportError as e:
    logger.error(f"Failed to import feature modules from {FEATURE_LIB_PATH}: {e}")
    sys.exit(1)

def get_atom_features(atom, residue, electric, hydro, sasa, is_in_pocket, is_donor, is_acceptor):
    """Construct feature vector for an atom. (Matches pretrain logic)"""
    # Atom Type (C, N, O, S, Other) - 5 dim
    atom_types = ['C', 'N', 'O', 'S']
    atom_type_vec = [1 if atom.element == t else 0 for t in atom_types]
    if sum(atom_type_vec) == 0:
        atom_type_vec.append(1) # Other
    else:
        atom_type_vec.append(0)
        
    # Residue Type - 20 dim
    aa_types = [
        'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
        'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR'
    ]
    resname = residue.get_resname().strip().upper()
    res_vec = [1 if resname == aa else 0 for aa in aa_types]
    if sum(res_vec) == 0:
        res_vec.append(1) # Other
    else:
        res_vec.append(0)
        
    # Features: Electric, Hydro, SASA, Pocket, Donor, Acceptor
    # Note: Pretrain script uses `float(is_in_pocket)`
    features = atom_type_vec + res_vec + [electric, hydro, sasa, float(is_in_pocket), float(is_donor), float(is_acceptor)]
    return features

def pdb_to_graph(pdb_file, electric_pdb, hydro_pdb, sasa_pdb, pocket_pkl, hbond_pkl, dna_pdb_file=None):
    """Convert molecules to Graph."""
    parser = PDBParser(QUIET=True)
    
    # Load DNA structure if available
    dna_coords = []
    if dna_pdb_file and dna_pdb_file.exists():
        try:
            struct_dna = parser.get_structure('dna', str(dna_pdb_file))
            for model in struct_dna:
                for chain in model:
                    for residue in chain:
                        # Try to find C1' or C1*
                        c1 = None
                        if 'C1\'' in residue: c1 = residue['C1\'']
                        elif 'C1*' in residue: c1 = residue['C1*']
                        
                        if c1:
                            dna_coords.append(c1.get_coord())
        except Exception as e:
            logger.warning(f"Failed to load DNA structure from {dna_pdb_file}: {e}")

    # Load structures
    try:
        struct_orig = parser.get_structure('orig', str(pdb_file))
        struct_elec = parser.get_structure('elec', str(electric_pdb))
        struct_hydro = parser.get_structure('hydro', str(hydro_pdb))
        struct_sasa = parser.get_structure('sasa', str(sasa_pdb))
    except Exception as e:
        logger.error(f"Error parsing PDBs for {pdb_file}: {e}")
        return None

    # Load pocket atoms
    pocket_atoms_indices = set()
    if pocket_pkl.exists():
        try:
            with open(pocket_pkl, 'rb') as f:
                pocket_atoms_indices = pickle.load(f)
        except Exception as e:
            logger.warning(f"Error loading pocket pkl {pocket_pkl}: {e}")

    # Load H-bond features
    donor_indices = set()
    acceptor_indices = set()
    if hbond_pkl.exists():
        try:
            with open(hbond_pkl, 'rb') as f:
                hbond_data = pickle.load(f)
                donor_indices = hbond_data.get('donors', set())
                acceptor_indices = hbond_data.get('acceptors', set())
        except Exception as e:
            logger.warning(f"Error loading hbond pkl {hbond_pkl}: {e}")
        
    atoms_orig = list(struct_orig.get_atoms())
    
    # Helper to map atoms: (res_id, atom_name) -> atom object
    def map_atoms(structure):
        mapping = {}
        for atom in structure.get_atoms():
            key = (atom.get_parent().id, atom.name)
            mapping[key] = atom
        return mapping

    map_elec = map_atoms(struct_elec)
    map_hydro = map_atoms(struct_hydro)
    map_sasa = map_atoms(struct_sasa)
    
    # Count mismatches for logging
    missing_elec = 0
    
    node_features = []
    coords = []
    
    for i in range(len(atoms_orig)):
        atom = atoms_orig[i]
        res = atom.get_parent()
        key = (res.id, atom.name)
        
        # Get B-factor encoded features with fallback
        elec_val = 0.0
        if key in map_elec:
            elec_val = map_elec[key].get_bfactor()
        else:
            missing_elec += 1
            
        hydro_val = 0.0
        if key in map_hydro:
            hydro_val = map_hydro[key].get_bfactor()
            
        sasa_val = 0.0
        if key in map_sasa:
            sasa_val = map_sasa[key].get_bfactor()
        
        atom_serial = atom.get_serial_number()
        
        # Check pocket status
        is_in_pocket = atom_serial in pocket_atoms_indices
        
        is_donor = atom_serial in donor_indices
        is_acceptor = atom_serial in acceptor_indices
        
        feat = get_atom_features(atom, res, elec_val, hydro_val, sasa_val, is_in_pocket, is_donor, is_acceptor)
        node_features.append(feat)
        coords.append(atom.get_coord())
        
    if missing_elec > 0:
        logger.warning(f"{pdb_file.name}: {missing_elec}/{len(atoms_orig)} atoms missing electric features (used 0.0).")

    x = torch.tensor(node_features, dtype=torch.float)
    pos = torch.tensor(np.array(coords), dtype=torch.float)
    
    data = {'x': x, 'pos': pos}
    if dna_coords:
        data['dna_backbone_pos'] = torch.tensor(np.array(dna_coords), dtype=torch.float)
        
    return data

def process_single_file(args):
    """Process a single PDB."""
    f, output_dir, apbs_exe = args
    
    try:
        # Directories
        graphs_dir = output_dir / 'graphs'
        inter_dir = output_dir / 'intermediate'
        
        pqr_dir = inter_dir / 'pqr'
        elec_dir = inter_dir / 'electric'
        hydro_dir = inter_dir / 'hydro'
        sasa_dir = inter_dir / 'sasa'
        pocket_dir = inter_dir / 'pocket'
        hbond_dir = inter_dir / 'hbond'
        
        full_stem = f.stem # e.g. A0A0U3DCV9_287_interface
        output_stem = full_stem # Use same name
        
        # Check target
        output_graph = graphs_dir / f"{output_stem}.pt"
        if output_graph.exists():
            return None # Skip
            
        # 1. Electrostatics (APBS)
        # Note: calculate_electrostatics generates PQR and then Electric PDB
        if not calculate_electrostatics(f, pqr_dir, elec_dir, apbs_exe):
             return f"Electrostatics failed for {f.name}"
             
        electric_pdb = elec_dir / f"{full_stem}_electric.pdb"
        pqr_file = pqr_dir / f"{full_stem}.pqr"
        
        # 2. Hydrophobicity
        hydro_pdb = hydro_dir / f"{output_stem}_hydro.pdb"
        if not calculate_hydrophobicity(f, hydro_pdb):
             return f"Hydrophobicity failed for {f.name}"
             
        # 3. SASA
        sasa_pdb = sasa_dir / f"{output_stem}_sasa.pdb"
        run_freesasa(f, sasa_pdb)
        if not sasa_pdb.exists():
             return f"SASA failed for {f.name}"
             
        # 4. Pocket (Geometric)
        # Note: Pocket atoms are now pre-calculated in 01_extract_interface.py
        pocket_pkl = pocket_dir / f"{output_stem}_pocket_atoms.pkl"
        if not pocket_pkl.exists():
             # Check if interface_dir has it (since 01_extract_interface saves it there)
             interface_pocket_pkl = f.parent / f"{output_stem}_pocket_atoms.pkl"
             if interface_pocket_pkl.exists():
                 # Copy or link? Just use it.
                 pocket_pkl = interface_pocket_pkl
             else:
                 # Fallback: if not found, we could run it, but better to warn
                 logger.warning(f"Pocket pkl not found for {f.name}")
        
        # 5. H-Bond (uses PQR from step 1)
        if pqr_file.exists():
             process_pqr_file(pqr_file, hbond_dir)
        hbond_pkl = hbond_dir / f"{output_stem}_hbond.pkl"
        
        # --- NEW: Identify DNA PDB ---
        dna_pdb_file = f.parent / f"{full_stem.replace('_interface', '_dna')}.pdb"
        # -----------------------------
        
        # 6. Build Graph
        data = pdb_to_graph(f, electric_pdb, hydro_pdb, sasa_pdb, pocket_pkl, hbond_pkl, dna_pdb_file)
        
        if data is not None:
            torch.save(data, output_graph)
            return None # Success
        else:
            return f"Graph build failed for {f.name}"

    except Exception as e:
        return f"Exception for {f.name}: {str(e)}"

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input_dir', required=True, help="Directory containing interface PDBs")
    parser.add_argument('--output_dir', required=True, help="Base output directory")
    parser.add_argument('--apbs_exe', default='apbs', help="APBS executable")
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    
    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    
    # Create directories
    graphs_dir = output_dir / 'graphs'
    graphs_dir.mkdir(parents=True, exist_ok=True)
    
    inter_dir = output_dir / 'intermediate'
    for name in ['pqr', 'electric', 'hydro', 'sasa', 'pocket', 'hbond']:
        (inter_dir / name).mkdir(parents=True, exist_ok=True)
        
    # Find files
    files = list(input_dir.glob('*_interface.pdb'))
    logger.info(f"Found {len(files)} interface PDBs in {input_dir}")
    
    task_args = [(f, output_dir, args.apbs_exe) for f in files]
    
    success_count = 0
    error_count = 0
    
    if args.workers == 1:
        for task in tqdm(task_args, total=len(files)):
            res = process_single_file(task)
            if res is None: success_count += 1
            else: 
                error_count += 1
                logger.warning(res)
    else:
        with Pool(args.workers) as pool:
            for res in tqdm(pool.imap_unordered(process_single_file, task_args), total=len(files)):
                if res is None: success_count += 1
                else: 
                    error_count += 1
                    logger.warning(res)
                    
    logger.info(f"Done. Success: {success_count}, Errors: {error_count}")
    
if __name__ == '__main__':
    main()
