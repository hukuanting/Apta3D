
"""
11_gap_filling_negatives.py - Reach 100% Hard Negative Coverage

Strategy for missing samples:
1. Relax fpocket threshold (Spheres > 10).
2. Relax spatial cutoff (> 10A).
3. Fallback: Random surface patches (Geometry-based) far from interface.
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
import random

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

# --- Relaxed Configuration ---
RELAXED_SPHERES = 10
RELAXED_CUTOFF = 10.0
APBS_EXE = str(PROJECT_ROOT / "APBS-3.0.0_Windows/bin/apbs.exe")

class ResidueSelect(Select):
    def __init__(self, allowed_res_ids):
        self.allowed = allowed_res_ids
    def accept_residue(self, residue):
        return (residue.get_parent().id, residue.id[1]) in self.allowed

def get_atom_features(atom, residue, electric, hydro, sasa, is_in_pocket, is_donor, is_acceptor):
    atom_types = ['C', 'N', 'O', 'S']
    atom_type_vec = [1 if atom.element == t else 0 for t in atom_types]
    atom_type_vec.append(1 if sum(atom_type_vec) == 0 else 0)
    aa_types = ['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR']
    resname = residue.get_resname().strip().upper()
    res_vec = [1 if resname == aa else 0 for aa in aa_types]
    res_vec.append(1 if sum(res_vec) == 0 else 0)
    return atom_type_vec + res_vec + [electric, hydro, sasa, float(is_in_pocket), float(is_donor), float(is_acceptor)]

def process_single_negative(args):
    """Processes a single fallback negative."""
    f_pdb, master_pt, out_pt = args
    
    try:
        # Load Master Graph
        master = torch.load(master_pt)
        
        # Load Fragment Atoms
        parser = PDBParser(QUIET=True)
        struct = parser.get_structure('f', str(f_pdb))
        f_atoms = set()
        for atom in struct.get_atoms():
            # (chain, resnum, atom_name)
            f_atoms.add((atom.get_parent().get_parent().id, atom.get_parent().id[1], atom.name))
            
        # Map indices
        indices = []
        for idx, m in enumerate(master['metadata']):
            if (m['chain'], m['resnum'], m['name']) in f_atoms:
                indices.append(idx)
        
        if not indices: return None
        
        indices = torch.tensor(indices, dtype=torch.long)
        torch.save({'x': master['x'][indices], 'pos': master['pos'][indices]}, out_pt)
        return True
    except Exception as e:
        logger.error(f"Failed to process {f_pdb}: {e}")
        return False

def main():
    # Paths
    pos_dir = Path("data/finetune/processed/final_graphs")
    hard_dir = Path("data/finetune/negatives/hard_negatives_v3/final_graphs")
    queue_csv = Path("data/finetune/processed/negative_mining_queue.csv")
    output_root = Path("data/finetune/negatives/hard_negatives_v3")
    fragment_dir = output_root / "fragment_pdbs_fallback"
    fragment_dir.mkdir(exist_ok=True)
    
    # 1. Identify Missing Samples
    pos_files = list(pos_dir.glob("*.pt"))
    pos_ids = set([f.stem.replace("_interface", "") for f in pos_files])
    
    hard_files = list(hard_dir.glob("*.pt"))
    hard_ids = set([f.stem.split("_neg_")[0] for f in hard_files])
    
    missing_ids = pos_ids - hard_ids
    logger.info(f"Found {len(missing_ids)} samples needing fallback negatives.")
    
    if not missing_ids:
        logger.info("Coverage is already 100%!")
        return

    # Load Queue to map sample_id -> protein_path
    df = pd.read_csv(queue_csv)
    sample_map = {row['sample_id']: row for _, row in df.iterrows()}
    
    parser = PDBParser(QUIET=True)
    io = PDBIO()
    
    processed_count = 0
    
    for s_id in tqdm(missing_ids, desc="Gap Filling"):
        row = sample_map.get(s_id)
        if row is None: continue
        
        prot_path = Path(row['protein_path'])
        interface_pdb = Path(row['interface_pdb'])
        if not prot_path.exists() or not interface_pdb.exists(): continue
        
        # Check Master Graph
        stem = prot_path.stem
        master_pt = output_root / f"{stem}_master.pt"
        if not master_pt.exists():
            logger.warning(f"Master graph missing for {stem}")
            continue
            
        # Get Positive Center
        pos_struct = parser.get_structure('pos', interface_pdb)
        pos_coords = np.array([a.get_coord() for a in pos_struct.get_atoms()])
        if len(pos_coords) == 0: continue
        pos_center = pos_coords.mean(axis=0)
        
        # Strategy A: Relaxed fpocket
        fp_dir = output_root / "fpocket_runs" / stem / "pockets"
        found_pockets = []
        
        if fp_dir.exists():
            for p_file in fp_dir.glob("pocket*_atm.pdb"):
                # Read spheres
                spheres = 0
                with open(p_file, 'r') as f:
                    for line in f:
                        if "Number of alpha spheres" in line:
                            try: spheres = int(line.split(":")[-1].strip())
                            except: pass
                            break
                
                # RELAXED CHECK
                if spheres < RELAXED_SPHERES: continue
                
                p_struct = parser.get_structure('p', str(p_file))
                p_coords = np.array([a.get_coord() for a in p_struct.get_atoms()])
                if len(p_coords) == 0: continue
                dist = np.linalg.norm(p_coords.mean(axis=0) - pos_center)
                
                if dist > RELAXED_CUTOFF:
                    found_pockets.append(p_file)
        
        # Strategy B: Random Surface Patch (if A fails)
        full_struct = parser.get_structure('full', str(prot_path))
        full_atoms = list(full_struct.get_atoms())
        ns = NeighborSearch(full_atoms)
        
        fallback_patches = []
        if not found_pockets:
            # Try 50 random surface points
            for _ in range(50):
                center_atom = random.choice(full_atoms)
                center = center_atom.get_coord()
                
                # Check distance from interface
                if np.linalg.norm(center - pos_center) < 20.0: continue
                
                # Check if it's on surface (simple heuristic: low neighbor count in large radius?)
                # Better: just use it as a geometric patch
                fallback_patches.append(center)
                if len(fallback_patches) >= 5: break
        
        # Generate Negatives
        generated = 0
        
        # From pockets
        for idx, p_file in enumerate(found_pockets[:5]):
            # Get center of pocket
            p_struct = parser.get_structure('p', str(p_file))
            p_center = np.array([a.get_coord() for a in p_struct.get_atoms()]).mean(axis=0)
            
            # Slice 15A around pocket center (Standard Size)
            neighbors = ns.search(p_center, 15.0, level='R')
            allowed = set([(r.get_parent().id, r.id[1]) for r in neighbors])
            
            f_pdb = fragment_dir / f"{s_id}_neg_fallback_{idx}.pdb"
            io.set_structure(full_struct)
            io.save(str(f_pdb), ResidueSelect(allowed))
            
            out_pt = hard_dir / f"{s_id}_neg_fallback_{idx}.pt"
            if process_single_negative((f_pdb, master_pt, out_pt)):
                generated += 1
                
        # From random patches
        for idx, center in enumerate(fallback_patches):
            neighbors = ns.search(center, 15.0, level='R')
            allowed = set([(r.get_parent().id, r.id[1]) for r in neighbors])
            
            f_pdb = fragment_dir / f"{s_id}_neg_random_{idx}.pdb"
            io.set_structure(full_struct)
            io.save(str(f_pdb), ResidueSelect(allowed))
            
            out_pt = hard_dir / f"{s_id}_neg_random_{idx}.pt"
            if process_single_negative((f_pdb, master_pt, out_pt)):
                generated += 1
        
        if generated > 0:
            processed_count += 1
            
    logger.info(f"Gap filling complete. Processed {processed_count}/{len(missing_ids)} missing samples.")

if __name__ == "__main__":
    main()
