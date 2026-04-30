
"""
08_extract_full_protein_features.py

Extracts features for FULL minimized proteins.
This allows us to slice these features for any pocket/interface without re-running APBS.
"""

import os
import sys
import argparse
import logging
import torch
import numpy as np
import pandas as pd
import pickle
from pathlib import Path
from multiprocessing import Pool
from tqdm import tqdm
from Bio.PDB import PDBParser
import warnings

warnings.filterwarnings('ignore')
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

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
    logger.error(f"Failed to import feature modules: {e}")
    sys.exit(1)

def get_atom_features(atom, residue, electric, hydro, sasa, is_in_pocket, is_donor, is_acceptor):
    atom_types = ['C', 'N', 'O', 'S']
    atom_type_vec = [1 if atom.element == t else 0 for t in atom_types]
    if sum(atom_type_vec) == 0: atom_type_vec.append(1)
    else: atom_type_vec.append(0)
        
    aa_types = [
        'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
        'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR'
    ]
    resname = residue.get_resname().strip().upper()
    res_vec = [1 if resname == aa else 0 for aa in aa_types]
    if sum(res_vec) == 0: res_vec.append(1)
    else: res_vec.append(0)
        
    features = atom_type_vec + res_vec + [electric, hydro, sasa, float(is_in_pocket), float(is_donor), float(is_acceptor)]
    return features

def process_protein(args):
    f, output_dir, apbs_exe = args
    try:
        graphs_dir = output_dir / 'graphs'
        inter_dir = output_dir / 'intermediate'
        for d in ['pqr', 'electric', 'hydro', 'sasa', 'pocket', 'hbond']:
            (inter_dir / d).mkdir(parents=True, exist_ok=True)
            
        stem = f.stem
        output_graph = graphs_dir / f"{stem}.pt"
        if output_graph.exists(): return None
            
        # 1. Electrostatics
        if not calculate_electrostatics(f, inter_dir / 'pqr', inter_dir / 'electric', apbs_exe):
             return f"Electrostatics failed for {f.name}"
             
        electric_pdb = inter_dir / 'electric' / f"{stem}_electric.pdb"
        pqr_file = inter_dir / 'pqr' / f"{stem}.pqr"
        
        # 2. Hydrophobicity
        hydro_pdb = inter_dir / 'hydro' / f"{stem}_hydro.pdb"
        calculate_hydrophobicity(f, hydro_pdb)
             
        # 3. SASA
        sasa_pdb = inter_dir / 'sasa' / f"{stem}_sasa.pdb"
        run_freesasa(f, sasa_pdb)
             
        # 4. Pocket (Geometric)
        pocket_dir = inter_dir / 'pocket'
        detect_pockets(f, pocket_dir)
        pocket_pkl = pocket_dir / f"{stem}_pocket_atoms.pkl"
        
        # 5. H-Bond
        if pqr_file.exists():
             process_pqr_file(pqr_file, inter_dir / 'hbond')
        hbond_pkl = inter_dir / 'hbond' / f"{stem}_hbond.pkl"
        
        # 6. Build Graph
        parser = PDBParser(QUIET=True)
        struct_orig = parser.get_structure('orig', str(f))
        struct_elec = parser.get_structure('elec', str(electric_pdb))
        struct_hydro = parser.get_structure('hydro', str(hydro_pdb))
        struct_sasa = parser.get_structure('sasa', str(sasa_pdb))
        
        with open(pocket_pkl, 'rb') as pf: pocket_atoms = pickle.load(pf)
        with open(hbond_pkl, 'rb') as hf: 
            hbond_data = pickle.load(hf)
            donors = hbond_data.get('donors', set())
            acceptors = hbond_data.get('acceptors', set())
            
        def map_atoms(structure):
            mapping = {}
            for atom in structure.get_atoms():
                key = (atom.get_parent().id, atom.name, atom.get_parent().get_id())
                mapping[key] = atom
            return mapping

        map_elec = map_atoms(struct_elec)
        map_hydro = map_atoms(struct_hydro)
        map_sasa = map_atoms(struct_sasa)
        
        node_features = []
        coords = []
        atom_metadata = [] # To help with slicing later: (res_id, atom_name, serial)
        
        for atom in struct_orig.get_atoms():
            res = atom.get_parent()
            key = (res.id, atom.name, res.get_id())
            
            elec_val = map_elec[key].get_bfactor() if key in map_elec else 0.0
            hydro_val = map_hydro[key].get_bfactor() if key in map_hydro else 0.0
            sasa_val = map_sasa[key].get_bfactor() if key in map_sasa else 0.0
            
            serial = atom.get_serial_number()
            is_in_pocket = serial in pocket_atoms
            is_donor = serial in donors
            is_acceptor = serial in acceptors
            
            feat = get_atom_features(atom, res, elec_val, hydro_val, sasa_val, is_in_pocket, is_donor, is_acceptor)
            node_features.append(feat)
            coords.append(atom.get_coord())
            atom_metadata.append({'res_id': res.id, 'atom_name': atom.name, 'serial': serial, 'res_full_id': res.get_id()})
            
        data = {
            'x': torch.tensor(node_features, dtype=torch.float),
            'pos': torch.tensor(np.array(coords), dtype=torch.float),
            'metadata': atom_metadata
        }
        torch.save(data, output_graph)
        return None
    except Exception as e:
        return f"Error for {f.name}: {e}"

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input_dir', default='data/finetune/processed/minimized_proteins')
    parser.add_argument('--output_dir', default='data/finetune/processed/full_protein_features')
    parser.add_argument('--apbs_exe', default='APBS-3.0.0_Windows/bin/apbs.exe')
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    
    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / 'graphs').mkdir(exist_ok=True)
    
    # We only process proteins mentioned in finetune_metadata
    metadata = pd.read_csv('data/finetune/processed/finetune_metadata.csv')
    uniprots = set(metadata['uniprot_id'].str.lower().unique())
    
    files = []
    for f in input_dir.glob('*.pdb'):
        # Check if uniprot is in filename
        stem_lower = f.stem.lower()
        if any(u in stem_lower for u in uniprots):
            files.append(f)
            
    logger.info(f"Found {len(files)} relevant minimized proteins.")
    task_args = [(f, output_dir, args.apbs_exe) for f in files]
    
    with Pool(args.workers) as pool:
        for res in tqdm(pool.imap_unordered(process_protein, task_args), total=len(files)):
            if res: logger.warning(res)

if __name__ == '__main__':
    main()
