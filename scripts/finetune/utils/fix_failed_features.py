# -*- coding: utf-8 -*-
"""
fix_failed_features.py
Fix PDB files with Multiple Occupancy issues and retry feature extraction.
"""

import os
import sys
from pathlib import Path
import logging
import pickle
import numpy as np
import torch
from Bio.PDB import PDBParser, PDBIO, Select

logging.basicConfig(level=logging.INFO, format='%(message)s')
logger = logging.getLogger(__name__)

# Add feature extraction path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / 'scripts' / 'feature_extraction'))

from calculate_electric import calculate_electrostatics
from calculate_hydrophobicity import calculate_hydrophobicity
from calculate_sas import run_freesasa
from calculate_pocket import detect_pockets
from calculate_hydrogenbond import process_pqr_file

class AltLocSelect(Select):
    def accept_atom(self, atom):
        altloc = atom.get_altloc()
        return altloc == ' ' or altloc == 'A' or altloc == ''

def clean_pdb(input_pdb, output_pdb):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('protein', str(input_pdb))
    io = PDBIO()
    io.set_structure(structure)
    io.save(str(output_pdb), AltLocSelect())
    return output_pdb.exists()

def get_atom_features(atom, residue, electric, hydro, sasa, is_in_pocket, is_donor, is_acceptor):
    atom_types = ['C', 'N', 'O', 'S']
    atom_type_vec = [1 if atom.element == t else 0 for t in atom_types]
    atom_type_vec.append(1 if sum(atom_type_vec) == 0 else 0)
    aa_types = ['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
                'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR']
    resname = residue.get_resname().strip().upper()
    res_vec = [1 if resname == aa else 0 for aa in aa_types]
    res_vec.append(1 if sum(res_vec) == 0 else 0)
    return atom_type_vec + res_vec + [electric, hydro, sasa, float(is_in_pocket), float(is_donor), float(is_acceptor)]

def pdb_to_graph(pdb_file, electric_pdb, hydro_pdb, sasa_pdb, pocket_pkl, hbond_pkl):
    parser = PDBParser(QUIET=True)
    struct_orig = parser.get_structure('orig', str(pdb_file))
    struct_elec = parser.get_structure('elec', str(electric_pdb))
    struct_hydro = parser.get_structure('hydro', str(hydro_pdb))
    struct_sasa = parser.get_structure('sasa', str(sasa_pdb))
    
    pocket_atoms_indices = set()
    if pocket_pkl.exists():
        with open(pocket_pkl, 'rb') as f:
            pocket_atoms_indices = pickle.load(f)
    
    donor_indices = set()
    acceptor_indices = set()
    if hbond_pkl.exists():
        with open(hbond_pkl, 'rb') as f:
            hbond_data = pickle.load(f)
            donor_indices = hbond_data.get('donors', set())
            acceptor_indices = hbond_data.get('acceptors', set())
    
    atoms_orig = list(struct_orig.get_atoms())
    atoms_elec = list(struct_elec.get_atoms())
    atoms_hydro = list(struct_hydro.get_atoms())
    atoms_sasa = list(struct_sasa.get_atoms())
    
    if not (len(atoms_orig) == len(atoms_elec) == len(atoms_hydro) == len(atoms_sasa)):
        return None
    
    node_features = []
    coords = []
    
    for i in range(len(atoms_orig)):
        atom = atoms_orig[i]
        res = atom.get_parent()
        elec_val = atoms_elec[i].get_bfactor()
        hydro_val = atoms_hydro[i].get_bfactor()
        sasa_val = atoms_sasa[i].get_bfactor()
        atom_serial = atom.get_serial_number()
        is_pocket = atom_serial in pocket_atoms_indices
        is_donor = atom_serial in donor_indices
        is_acceptor = atom_serial in acceptor_indices
        feat = get_atom_features(atom, res, elec_val, hydro_val, sasa_val, is_pocket, is_donor, is_acceptor)
        node_features.append(feat)
        coords.append(atom.get_coord())
    
    return {'x': torch.tensor(node_features, dtype=torch.float), 
            'pos': torch.tensor(np.array(coords), dtype=torch.float)}

def main():
    failed_files = [
        'P00698_154_interface', 'P00698_155_interface',
        'P01116_265_interface', 'P01116_266_interface', 'P01116_268_interface',
        'P01116_270_interface', 'P01116_271_interface', 'P01116_272_interface', 'P01116_319_interface',
        'P01854_549_interface', 'P02649_534_interface',
        'P08603_347_interface', 'P08603_348_interface', 'P08603_349_interface',
        'P08603_350_interface', 'P08603_351_interface', 'P08603_352_interface',
        'P27958_139_interface', 'Q988B7_499_interface', 'Q9NPF7_495_interface',
    ]
    
    interface_dir = Path('data/finetune/processed/interfaces')
    cleaned_dir = Path('data/finetune/processed/interfaces_cleaned')
    cleaned_dir.mkdir(parents=True, exist_ok=True)
    
    output_dir = Path('data/finetune/processed/features')
    apbs_exe = 'APBS-3.0.0_Windows/bin/apbs.exe'
    
    inter_dir = output_dir / 'intermediate'
    pqr_dir = inter_dir / 'pqr'
    elec_dir = inter_dir / 'electric'
    hydro_dir = inter_dir / 'hydro'
    sasa_dir = inter_dir / 'sasa'
    pocket_dir = inter_dir / 'pocket'
    hbond_dir = inter_dir / 'hbond'
    graphs_dir = output_dir / 'graphs'
    
    success_count = 0
    for stem in failed_files:
        logger.info(f"\nProcessing: {stem}")
        
        orig_pdb = interface_dir / f"{stem}.pdb"
        if not orig_pdb.exists():
            logger.error(f"  Original PDB not found")
            continue
        
        cleaned_pdb = cleaned_dir / f"{stem}.pdb"
        if not clean_pdb(orig_pdb, cleaned_pdb):
            logger.error(f"  Failed to clean PDB")
            continue
        logger.info(f"  Cleaned PDB saved")
        
        try:
            if not calculate_electrostatics(cleaned_pdb, pqr_dir, elec_dir, apbs_exe):
                logger.error(f"  Electrostatics failed")
                continue
            
            electric_pdb = elec_dir / f"{stem}_electric.pdb"
            pqr_file = pqr_dir / f"{stem}.pqr"
            
            hydro_pdb = hydro_dir / f"{stem}_hydro.pdb"
            calculate_hydrophobicity(cleaned_pdb, hydro_pdb)
            
            sasa_pdb = sasa_dir / f"{stem}_sasa.pdb"
            run_freesasa(cleaned_pdb, sasa_pdb)
            
            pocket_pkl = pocket_dir / f"{stem}_pocket_atoms.pkl"
            detect_pockets(cleaned_pdb, pocket_pkl)
            
            if pqr_file.exists():
                process_pqr_file(pqr_file, hbond_dir)
            hbond_pkl = hbond_dir / f"{stem}_hbond.pkl"
            
            data = pdb_to_graph(cleaned_pdb, electric_pdb, hydro_pdb, sasa_pdb, pocket_pkl, hbond_pkl)
            
            if data is not None:
                output_graph = graphs_dir / f"{stem}.pt"
                torch.save(data, output_graph)
                logger.info(f"  SUCCESS: Graph saved")
                success_count += 1
            else:
                logger.error(f"  Graph building failed")
                
        except Exception as e:
            logger.error(f"  Exception: {e}")
    
    logger.info(f"\n{'='*40}")
    logger.info(f"Fixed: {success_count}/{len(failed_files)}")

if __name__ == '__main__':
    main()
