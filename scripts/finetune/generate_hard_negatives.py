
"""
generate_hard_negatives.py - Intra-protein Hard Negative Mining

Workflow:
1. Run fpocket on minimized proteins.
2. Filter pockets based on size (alpha spheres > 35).
3. Exclude pockets that overlap with the true binding interface.
4. Save remaining pockets as hard negative protein fragments.
"""

import os
import sys
import pandas as pd
from pathlib import Path
import logging
import pickle
import subprocess
import shutil
from tqdm import tqdm
from Bio.PDB import PDBParser, PDBIO, Select, NeighborSearch

# Setup logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

class FragmentSelect(Select):
    def __init__(self, atom_serials):
        self.atom_serials = atom_serials
    def accept_atom(self, atom):
        return atom.get_serial_number() in self.atom_serials

def run_fpocket(pdb_path, output_root):
    """Runs fpocket via Docker and returns the output directory."""
    pdb_path = Path(pdb_path).absolute()
    base_name = pdb_path.stem
    pdb_dir = pdb_path.parent
    
    # Command to run fpocket
    command = [
        "docker", "run", "--rm",
        "-v", f"{pdb_dir}:/data",
        "fpocket/fpocket",
        "fpocket", "-f", f"/data/{pdb_path.name}"
    ]
    
    try:
        subprocess.run(command, capture_output=True, text=True, check=True)
        fpocket_out_dir = pdb_dir / f"{base_name}_out"
        
        target_dir = Path(output_root) / base_name
        if target_dir.exists(): shutil.rmtree(target_dir)
        shutil.move(str(fpocket_out_dir), str(target_dir))
        return target_dir
    except Exception as e:
        logger.error(f"fpocket failed for {pdb_path}: {e}")
        return None

def get_pdb_residues(pdb_file):
    """Returns a set of (chain, res_num) for a given PDB."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('fragment', str(pdb_file))
    res_ids = set()
    for res in structure.get_residues():
        res_ids.add((res.get_parent().id, res.id[1]))
    return res_ids

def get_pdb_atoms(pdb_file):
    """Returns a set of atom serial numbers."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('fragment', str(pdb_file))
    serials = set()
    for atom in structure.get_atoms():
        serials.add(atom.get_serial_number())
    return serials

def main():
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--metadata_csv', default='data/finetune/processed/finetune_metadata.csv')
    parser.add_argument('--minimized_dir', default='data/finetune/processed/minimized_proteins')
    parser.add_argument('--interface_dir', default='data/finetune/processed/interface_fragments')
    parser.add_argument('--output_dir', default='data/finetune/negatives/hard_negatives')
    parser.add_argument('--min_alpha_spheres', type=int, default=20)
    parser.add_argument('--limit', type=int, default=None, help="Limit number of samples to process")
    args = parser.parse_args()

    metadata_df = pd.read_csv(args.metadata_csv)
    if args.limit:
        metadata_df = metadata_df.head(args.limit)
        logger.info(f"Limiting to first {args.limit} samples.")

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    pocket_pdb_dir = output_dir / "pockets"
    pocket_pdb_dir.mkdir(exist_ok=True)
    
    hard_neg_records = []
    
    # Track processed proteins to avoid redundant fpocket runs
    processed_proteins = {} # protein_stem -> fpocket_output_dir

    for _, row in tqdm(metadata_df.iterrows(), total=len(metadata_df), desc="Mining Hard Negatives"):
        sample_id = row['sample_id']
        uniprot_id = row['uniprot_id']
        interface_pdb = Path(args.interface_dir) / row['interface_pdb']
        
        if not interface_pdb.exists():
            continue
            
        # Find the protein file (case insensitive search)
        protein_path = None
        cands = list(Path(args.minimized_dir).glob(f"*{uniprot_id}*_minimized.pdb"))
        if cands:
            protein_path = cands[0]
            
        if not protein_path:
            logger.warning(f"Could not find minimized protein for {sample_id} (UniProt: {uniprot_id})")
            continue
            
        # 1. Run fpocket if not already done
        p_stem = protein_path.stem
        if p_stem not in processed_proteins:
            logger.info(f"Running fpocket for {p_stem}")
            processed_proteins[p_stem] = run_fpocket(protein_path, output_dir / "fpocket_runs")
            
        fp_dir = processed_proteins[p_stem]
        if not fp_dir: continue
        
        # 2. Get True Interface Residues
        true_res_ids = get_pdb_residues(interface_pdb)
        
        # 3. Analyze each pocket
        pockets_subdir = fp_dir / "pockets"
        if not pockets_subdir.exists(): continue
        
        # Look for pocket*_atm.pdb
        for p_pdb in pockets_subdir.glob("pocket*_atm.pdb"):
            alpha_count = 0
            # Read alpha sphere count from header
            with open(p_pdb, 'r') as f:
                for line in f:
                    if "Number of alpha spheres" in line:
                        parts = line.split(":")
                        if len(parts) > 1:
                            try:
                                alpha_count = int(parts[1].strip())
                            except:
                                pass
                        break
            
            if alpha_count < args.min_alpha_spheres:
                continue
                
            # Check overlap
            pocket_res_ids = get_pdb_residues(p_pdb)
            overlap = true_res_ids.intersection(pocket_res_ids)
            
            if not overlap:
                # This is a HARD NEGATIVE for this specific sample!
                neg_id = f"{sample_id}_neg_{p_pdb.stem.replace('_atm', '')}"
                neg_pdb_path = pocket_pdb_dir / f"{neg_id}.pdb"
                
                # Copy the pocket atoms to a new file
                parser = PDBParser(QUIET=True)
                struct = parser.get_structure('p', str(p_pdb))
                io = PDBIO()
                io.set_structure(struct)
                
                class ProteinOnly(Select):
                    def accept_residue(self, residue):
                        # pocket*_atm.pdb doesn't have STP usually, but keep logic for safety
                        return residue.get_resname() != "STP"
                
                io.save(str(neg_pdb_path), ProteinOnly())
                
                hard_neg_records.append({
                    'anchor_id': sample_id,
                    'negative_id': neg_id,
                    'negative_pdb': neg_pdb_path.name,
                    'alpha_spheres': alpha_count,
                    'type': 'intra_protein_decoy'
                })
                
    if hard_neg_records:
        df_neg = pd.DataFrame(hard_neg_records)
        df_neg.to_csv(output_dir / "hard_negative_metadata.csv", index=False)
        logger.info(f"Generated {len(df_neg)} hard negative pairs.")
    else:
        logger.error("No hard negatives found!")

if __name__ == "__main__":
    main()
