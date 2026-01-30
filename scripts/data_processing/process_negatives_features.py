import os
import sys
import argparse
import logging
import torch
import numpy as np
import pickle
from pathlib import Path
from tqdm import tqdm
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

# Setup paths
PROJECT_ROOT = Path(__file__).resolve().parents[2]
FEATURE_LIB_PATH = PROJECT_ROOT / 'scripts' / 'feature_extraction'
sys.path.append(str(FEATURE_LIB_PATH))
sys.path.append(str(PROJECT_ROOT / 'scripts' / 'finetune'))

# Import feature modules
try:
    from calculate_electric import calculate_electrostatics
    from calculate_hydrophobicity import calculate_hydrophobicity
    from calculate_sas import run_freesasa
    # from calculate_pocket import detect_pockets # Optional
    from calculate_hydrogenbond import identify_hbond_features, process_pqr_file
    # Reuse some logic from 04 script if possible, but better to reimplement cleanly
except ImportError as e:
    print(f"Error importing feature libs: {e}")
    sys.exit(1)

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

STANDARD_AA = set('ACDEFGHIKLMNPQRSTVWY')
TARGET_ESM_DIM = 640

def get_atom_features(atom, residue, electric, hydro, sasa, is_in_pocket, is_donor, is_acceptor):
    # Atom Type (5)
    atom_types = ['C', 'N', 'O', 'S']
    atom_type_vec = [1 if atom.element == t else 0 for t in atom_types]
    atom_type_vec.append(1 if sum(atom_type_vec) == 0 else 0) # Other
        
    # Residue Type (21)
    aa_types = [
        'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
        'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR'
    ]
    resname = residue.get_resname().strip().upper()
    res_vec = [1 if resname == aa else 0 for aa in aa_types]
    res_vec.append(1 if sum(res_vec) == 0 else 0) # Other
        
    features = atom_type_vec + res_vec + [electric, hydro, sasa, float(is_in_pocket), float(is_donor), float(is_acceptor)]
    return features

def process_negative_protein(pdb_path, esm_path, output_path, apbs_exe, temp_dir):
    try:
        stem = pdb_path.stem
        temp_subdir = temp_dir / stem
        temp_subdir.mkdir(parents=True, exist_ok=True)
        
        # 1. Electrostatics
        pqr_dir = temp_subdir / 'pqr'
        elec_dir = temp_subdir / 'electric'
        pqr_dir.mkdir(exist_ok=True)
        elec_dir.mkdir(exist_ok=True)
        
        if not calculate_electrostatics(pdb_path, pqr_dir, elec_dir, apbs_exe):
            logger.warning(f"APBS failed for {stem}")
            return False
            
        electric_pdb = elec_dir / f"{stem}_electric.pdb"
        pqr_file = pqr_dir / f"{stem}.pqr"
        
        # 2. Hydrophobicity
        hydro_dir = temp_subdir / 'hydro'
        hydro_dir.mkdir(exist_ok=True)
        hydro_pdb = hydro_dir / f"{stem}_hydro.pdb"
        if not calculate_hydrophobicity(pdb_path, hydro_pdb):
            logger.warning(f"Hydro failed for {stem}")
            return False
            
        # 3. SASA
        sasa_dir = temp_subdir / 'sasa'
        sasa_dir.mkdir(exist_ok=True)
        sasa_pdb = sasa_dir / f"{stem}_sasa.pdb"
        run_freesasa(pdb_path, sasa_pdb)
        if not sasa_pdb.exists():
            logger.warning(f"SASA failed for {stem}")
            return False
            
        # 4. H-Bond
        hbond_dir = temp_subdir / 'hbond'
        hbond_dir.mkdir(exist_ok=True)
        if pqr_file.exists():
            process_pqr_file(pqr_file, hbond_dir)
        hbond_pkl = hbond_dir / f"{stem}_hbond.pkl"
        
        donor_indices = set()
        acceptor_indices = set()
        if hbond_pkl.exists():
            try:
                with open(hbond_pkl, 'rb') as f:
                    hbond_data = pickle.load(f)
                    donor_indices = hbond_data.get('donors', set())
                    acceptor_indices = hbond_data.get('acceptors', set())
            except: pass

        # 5. Pocket (Skip for now, set to 0)
        is_in_pocket = False 
        
        # 6. Load Structures and Build Graph
        parser = PDBParser(QUIET=True)
        struct_orig = parser.get_structure('orig', str(pdb_path))
        struct_elec = parser.get_structure('elec', str(electric_pdb))
        struct_hydro = parser.get_structure('hydro', str(hydro_pdb))
        struct_sasa = parser.get_structure('sasa', str(sasa_pdb))
        
        atoms_orig = list(struct_orig.get_atoms())
        atoms_elec = list(struct_elec.get_atoms())
        atoms_hydro = list(struct_hydro.get_atoms())
        atoms_sasa = list(struct_sasa.get_atoms())
        
        if not (len(atoms_orig) == len(atoms_elec) == len(atoms_hydro) == len(atoms_sasa)):
            logger.warning(f"Atom mismatch for {stem}")
            return False

        # Load ESM2
        if not esm_path.exists():
            logger.warning(f"ESM2 missing for {stem}")
            return False
            
        esm_data = torch.load(esm_path)
        esm_emb = esm_data['embedding']
        
        # Standardize ESM dim
        if esm_emb.shape[-1] > TARGET_ESM_DIM:
            esm_emb = esm_emb[..., :TARGET_ESM_DIM]
        elif esm_emb.shape[-1] < TARGET_ESM_DIM:
            padding = torch.zeros(*esm_emb.shape[:-1], TARGET_ESM_DIM - esm_emb.shape[-1])
            esm_emb = torch.cat([esm_emb, padding], dim=-1)
            
        # Map ESM (residue level) to Atoms
        # We assume strict residue ordering in PDB matches ESM sequence order
        # Since we minimized the PDB, sequence might be cleaner.
        
        # Extract sequence from PDB to align with ESM
        res_list = []
        for atom in atoms_orig:
            res = atom.get_parent()
            if res not in res_list:
                res_list.append(res)
        
        # Simple mapping: Residue Index -> ESM Index
        # Assuming ESM was generated from THIS pdb (it was, in pipeline)
        
        node_features = []
        coords = []
        esm_node_features = []
        
        res_to_idx = {r: i for i, r in enumerate(res_list)}
        
        for i, atom in enumerate(atoms_orig):
            res = atom.get_parent()
            
            # Physical Features
            elec = atoms_elec[i].get_bfactor()
            hydro = atoms_hydro[i].get_bfactor()
            sasa = atoms_sasa[i].get_bfactor()
            atom_serial = atom.get_serial_number()
            is_donor = atom_serial in donor_indices
            is_acceptor = atom_serial in acceptor_indices
            
            feat = get_atom_features(atom, res, elec, hydro, sasa, False, is_donor, is_acceptor)
            node_features.append(feat)
            coords.append(atom.get_coord())
            
            # ESM Feature
            r_idx = res_to_idx[res]
            if r_idx < len(esm_emb):
                esm_node_features.append(esm_emb[r_idx])
            else:
                esm_node_features.append(torch.zeros(TARGET_ESM_DIM))

        x_phys = torch.tensor(node_features, dtype=torch.float)
        x_esm = torch.stack(esm_node_features)
        x_combined = torch.cat([x_phys, x_esm], dim=-1)
        pos = torch.tensor(np.array(coords), dtype=torch.float)
        
        # Save
        data = {
            'x': x_combined,
            'pos': pos,
            'sample_id': f"NEG_{stem}"
        }
        torch.save(data, output_path)
        return True

    except Exception as e:
        logger.error(f"Error processing {pdb_path.name}: {e}")
        return False

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input_dir', default='data/finetune/processed/negatives/minimized')
    parser.add_argument('--esm_dir', default='data/finetune/processed/negatives/esm2')
    parser.add_argument('--output_dir', default='data/finetune/processed/negatives/final')
    parser.add_argument('--apbs_exe', default=r"C:\Users\User\Desktop\mLab\code\project\APBS-3.0.0_Windows\bin\apbs.exe")
    parser.add_argument('--workers', type=int, default=1) # APBS might fail with multiprocessing on Windows if not careful
    args = parser.parse_args()
    
    input_dir = Path(args.input_dir)
    esm_dir = Path(args.esm_dir)
    output_dir = Path(args.output_dir)
    temp_dir = output_dir.parent / 'temp_features'
    
    output_dir.mkdir(parents=True, exist_ok=True)
    temp_dir.mkdir(parents=True, exist_ok=True)
    
    files = list(input_dir.glob('*.pdb'))
    logger.info(f"Processing {len(files)} negative proteins...")
    
    success = 0
    for f in tqdm(files):
        # Determine matching ESM file
        # Minimized: {id}_minimized.pdb
        # ESM: {id}_esm2.pt (Wait, process_hard_negatives used {id}_esm2.pt)
        # Check stem logic
        stem = f.stem
        if stem.endswith('_minimized'):
            id_stem = stem[:-10] # remove _minimized
        else:
            id_stem = stem
            
        esm_file = esm_dir / f"{id_stem}_esm2.pt"
        output_file = output_dir / f"{id_stem}_esm2.pt" # Keep .pt extension
        
        if output_file.exists():
            success += 1
            continue
            
        if process_negative_protein(f, esm_file, output_file, args.apbs_exe, temp_dir):
            success += 1
            
    logger.info(f"Done. Processed {success}/{len(files)}")

if __name__ == "__main__":
    main()
