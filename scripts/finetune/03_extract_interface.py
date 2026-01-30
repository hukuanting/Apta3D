
"""
01_extract_interface.py

Finetune Interface Extraction (Updated for Minimized Structures)
基於 data/finetune/processed/finetune_metadata_mapping.csv 執行。

邏輯:
1. 從 AF3 Complex (CIF) 識別 Interface Residues (Chain, ResNum)。
2. 從 Minimized Protein (PDB) 提取對應的結構片段。
   (這是為了確保特徵提取時輸入結構經過了 OpenMM 優化，與 Pretrain 一致)

輸入:
  - Mapping CSV
  - AF3 CIF Files
  - Minimized Protein PDBs (data/finetune/processed/minimized_proteins)
  - Confidences JSON

輸出:
  - data/finetune/processed/interfaces/*.pdb
"""

import sys
import os
import json
import argparse
import logging
import pickle
import pandas as pd
from pathlib import Path
from multiprocessing import Pool
from tqdm import tqdm
import warnings
from Bio.PDB import PDBParser, MMCIFParser, PDBIO, Select, NeighborSearch
from Bio.SeqUtils import seq1
from collections import defaultdict

warnings.filterwarnings("ignore")

# Add feature extraction modules to path
PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
FEATURE_LIB_PATH = PROJECT_ROOT / 'scripts' / 'feature_extraction'
sys.path.append(str(FEATURE_LIB_PATH))

try:
    from calculate_pocket import detect_pockets
except ImportError:
    logger.warning("Could not import pocket detection module from feature_extraction")
    detect_pockets = None

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

class InterfaceSelect(Select):
    def __init__(self, interface_residues):
        self.interface_residues = interface_residues # Set of (chain_id, res_id)
    def accept_residue(self, residue):
        chain_id = residue.get_parent().id
        res_id = residue.id
        return (chain_id, res_id) in self.interface_residues

class DNASelect(Select):
    """Selects DNA residues from a structure."""
    def accept_residue(self, residue):
        resname = residue.get_resname().strip().upper()
        dna_resnames = {'DA', 'DT', 'DC', 'DG', 'DI', 'A', 'T', 'C', 'G', 'U'}
        return resname in dna_resnames or (len(resname) == 2 and resname[0] == 'D' and resname[1] in 'ATCG')

def get_interface_residues(structure, cutoff=10.0):
    dna_resnames = {'DA', 'DT', 'DC', 'DG', 'DI', 'A', 'T', 'C', 'G', 'U'}
    dna_atoms = []
    protein_atoms = []
    
    for model in structure:
        for chain in model:
            for residue in chain:
                resname = residue.get_resname().strip().upper()
                if resname in dna_resnames or (len(resname) == 2 and resname[0] == 'D' and resname[1] in 'ATCG'):
                    for atom in residue:
                        dna_atoms.append(atom)
                else:
                    for atom in residue:
                        protein_atoms.append(atom)
    
    if not dna_atoms or not protein_atoms:
        return set()
    
    ns = NeighborSearch(protein_atoms)
    interface_residues = set()
    for atom in dna_atoms:
        center = atom.get_coord()
        neighbors = ns.search(center, cutoff, level='R')
        for residue in neighbors:
            chain_id = residue.get_parent().id
            res_id = residue.id
            interface_residues.add((chain_id, res_id))
    return interface_residues

def read_confidence_metrics(json_path):
    try:
        with open(json_path, 'r') as f:
            data = json.load(f)
        return {
            'iptm': data.get('iptm'),
            'ptm': data.get('ptm'),
            'ranking_score': data.get('ranking_score'),
            'fraction_disordered': data.get('fraction_disordered')
        }
    except Exception as e:
        return {'iptm': None, 'ptm': None, 'ranking_score': None, 'fraction_disordered': None}

def parse_pocket_atoms(minimized_file, pocket_output_dir):
    """Parse fpocket output to extract atom serial numbers in pockets."""
    pocket_atoms = set()
    basename = Path(minimized_file).stem
    fpocket_dir = Path(pocket_output_dir) / basename
    
    # In calculate_pocket.py, move_fpocket_output moves the folder to output_dir / basename
    # and it contains a 'pockets' subfolder
    pockets_dir = fpocket_dir / "pockets"
    
    if not pockets_dir.exists():
        return set()
    
    for pocket_pdb in pockets_dir.glob("pocket*.pdb"):
        try:
            parser = PDBParser(QUIET=True)
            structure = parser.get_structure('pocket', str(pocket_pdb))
            for atom in structure.get_atoms():
                pocket_atoms.add(atom.get_serial_number())
        except Exception as e:
            logger.warning(f"Failed to parse {pocket_pdb}: {e}")
    return pocket_atoms

def align_sequences(target_seq, query_seq):
    """
    Align target_seq (from protein) and query_seq (from AF3).
    Returns a mapping dict: query_index -> target_index
    """
    from Bio import pairwise2
    
    # Local alignment is better when one is a fragment of the other
    alignments = pairwise2.align.localms(target_seq, query_seq, 2, -1, -0.5, -0.1)
    
    if not alignments:
        return {}
        
    top_aln = alignments[0]
    # For localms, seqA and seqB are the ALIGNED parts, 
    # but Bio.pairwise2 local alignment returns the full sequences with gaps
    # and start/end indices.
    aln_target = top_aln.seqA
    aln_query = top_aln.seqB
    
    # Map query index to target index
    mapping = {}
    target_idx = 0
    query_idx = 0
    
    for t_char, q_char in zip(aln_target, aln_query):
        is_target_res = t_char != '-'
        is_query_res = q_char != '-'
        
        if is_target_res and is_query_res:
             if t_char == q_char: # Exact match
                 mapping[query_idx] = target_idx
        
        if is_target_res: target_idx += 1
        if is_query_res: query_idx += 1
        
    return mapping

def find_matching_chain(af3_chain_seq, protein_structure):
    """
    Find layer of best matching chain in protein_structure for af3_chain_seq.
    Returns: (chain_id, mapping_dict, score)
    """
    best_score = -1
    best_chain = None
    best_mapping = {}
    
    # Extract calculated sequences from structure
    chain_seqs = {}
    for model in protein_structure:
        for chain in model:
            seq = []
            for res in chain:
                if res.id[0] == ' ':
                    try: seq.append(seq1(res.get_resname().strip().upper()))
                    except: pass
            chain_seqs[chain.id] = "".join(seq)
            
    # Compare
    for chain_id, p_seq in chain_seqs.items():
        if not p_seq: continue
        
        mapping = align_sequences(p_seq, af3_chain_seq)
        match_count = len(mapping)
        
        if match_count > best_score:
            best_score = match_count
            best_chain = chain_id
            best_mapping = mapping
            
    return best_chain, best_mapping, best_score

def process_row(args):
    row, complex_dir, minimized_dir, output_dir, cutoff = args
    
    sample_id = row['sample_id']
    cif_filename = row['cif_filename']
    cif_path = complex_dir / cif_filename
    
    # Cleaned/Minimized Protein Path
    # Original path: .../P12345.pdb or .../AF-P12345...cif
    # Minimized filename convention: {stem}_minimized.pdb
    orig_path = Path(str(row['protein_pdb_path']))
    minimized_filename = f"{orig_path.stem}_minimized.pdb"
    minimized_path = minimized_dir / minimized_filename
    
    # Check protein existence according to mapping
    p_exist_val = row.get('protein_exists', 'False')
    protein_exists = str(p_exist_val).lower() == 'true'
    
    output_pdb = output_dir / f"{sample_id}_interface.pdb"
    
    # Skip if done? (Optional)
    # if output_pdb.exists(): return ...
        
    try:
        # 1. Parse AF3 Complex (To find WHERE the interface is)
        if not cif_path.exists():
             return {'sample_id': sample_id, 'status': f'cif file not found: {cif_filename}'}
             
        # Use MMCIF for AF3
        parser = MMCIFParser(QUIET=True)
        complex_structure = parser.get_structure('complex', str(cif_path))
        
        # 2. Get Interface Residues (from AF3)
        interface_residues = get_interface_residues(complex_structure, cutoff)
        
        if not interface_residues:
            return {'sample_id': sample_id, 'status': 'no interface found in AF3'}
            
        io = PDBIO()
        
        # --- NEW: Save DNA Structure ---
        dna_output_pdb = output_dir / f"{sample_id}_dna.pdb"
        io.set_structure(complex_structure)
        io.save(str(dna_output_pdb), DNASelect())
        # ------------------------------
        
        mapped_success = False
        
        # 3. Map to Minimized Protein (The actual structure used for features)
        if protein_exists and minimized_path.exists():
             try:
                # Minimized is PDB format (forced by 00_prep_proteins.py)
                pdb_parser = PDBParser(QUIET=True)
                protein_structure = pdb_parser.get_structure('protein', str(minimized_path))
                
                mapped_interface = set()
                available_residues = set()
                for model in protein_structure:
                    for chain in model:
                        for residue in chain:
                             available_residues.add((chain.id, residue.id))
                
                # Interface residue IDs from AF3
                af3_interface_res = set(interface_residues) # Set of (chain, id_tuple)
                
                # A. Strict Match (Chain + ResNum)
                for (chain_id, res_id) in available_residues:
                    if (chain_id, res_id) in af3_interface_res:
                        mapped_interface.add((chain_id, res_id))
                
                # Debug info
                if len(mapped_interface) == 0:
                     logger.warning(f"Strict match failed entirely. AF3 Sample Res: {list(af3_interface_res)[:5]}")
                     logger.warning(f"Available Protein Res: {list(available_residues)[:5]}")
                
                # B. Loose Match (ResNum only) - Handle re-chaining
                # ... existing loose match logic ...
                # If strict match found less than 50% of expected residues, try ignoring chain
                interface_res_ids_set = {res_id for (_, res_id) in af3_interface_res}
                
                # C. Sequence Alignment Match (Fallback)
                if len(mapped_interface) < len(af3_interface_res) * 0.5:
                     logger.info(f"Fallback to Sequence Alignment for {sample_id}")
                     
                     # 1. Get AF3 interface residues and build sequence fragments
                     # Group by AF3 chain
                     af3_res_by_chain = defaultdict(list)
                     for c, r in af3_interface_res:
                         af3_res_by_chain[c].append(r)
                     
                     # structure_min = pdb_parser.get_structure('min', str(minimized_path)) # Redundant
                     protein_structure = pdb_parser.get_structure('protein', str(minimized_path))
                     
                     # Map each AF3 chain to best Minimize Chain
                     for af3_c, res_nums in af3_res_by_chain.items():
                         # Get AF3 Sequence for these residues? No, we need full AF3 sequence to align?
                         # Or just align the full chains.
                         # Loading full AF3 structure is expensive? We have 'structure' loaded above.
                         
                         # Get sequence of AF3 chain
                         af3_chain_obj = complex_structure[0][af3_c]
                         af3_seq_chars = []
                         af3_res_list = [] # (res_num, index)
                         
                         idx = 0
                         for res in af3_chain_obj:
                             if res.id[0] == ' ':
                                 try: 
                                     af3_seq_chars.append(seq1(res.get_resname().strip().upper()))
                                     af3_res_list.append(res.id[1]) # Keep track of original ID
                                     idx += 1
                                 except: pass
                         af3_seq = "".join(af3_seq_chars)
                         
                         # Find best match
                         target_chain_id, mapping, score = find_matching_chain(af3_seq, protein_structure)
                         
                         logger.info(f"Chain {af3_c} aligned to {target_chain_id} with score {score}")
                         
                         if target_chain_id:
                             # Convert AF3 Ref ResNum -> Index -> Target Index -> Target ResNum
                             # We need Target ResNum by Index
                             target_chain = protein_structure[0][target_chain_id]
                             target_res_by_idx = []
                             for res in target_chain:
                                 if res.id[0] == ' ': target_res_by_idx.append(res.id)
                                 
                             mapped_count = 0
                             for res_num in res_nums:
                                 # Find index of this res_num in AF3 seq
                                 # res_num is (het, resseq, icode) - we need resseq (res_num[1])
                                 if res_num[1] in af3_res_list:
                                     af3_idx = af3_res_list.index(res_num[1])
                                     if af3_idx in mapping:
                                         target_idx = mapping[af3_idx]
                                         if target_idx < len(target_res_by_idx):
                                             target_res_num = target_res_by_idx[target_idx]
                                             mapped_interface.add((target_chain_id, target_res_num))
                                             mapped_count += 1
                             logger.info(f"  Mapped {mapped_count}/{len(res_nums)} residues for chain {af3_c}")
                if len(mapped_interface) < len(interface_res_ids_set) * 0.5:
                    logger.debug(f"{sample_id}: Strict match low ({len(mapped_interface)}/{len(interface_res_ids_set)}), trying loose match")
                    
                    # Group available residues by their numeric residue ID
                    protein_num_map = {}
                    for (c, r) in available_residues:
                        res_num = r[1]
                        if res_num not in protein_num_map: protein_num_map[res_num] = []
                        protein_num_map[res_num].append((c, r))
                    
                    loose_mapped = set()
                    for res_id in interface_res_ids_set:
                        res_num = res_id[1]
                        if res_num in protein_num_map:
                            # If ambiguous (multiple chains has same res_num), try to pick one consistent chain?
                            # For simplicity, if interface was mostly in one chain in AF3, target that?
                            # For now, just pick the first one available.
                            loose_mapped.add(protein_num_map[res_num][0])
                    
                    if len(loose_mapped) > len(mapped_interface):
                        mapped_interface = loose_mapped
                        logger.debug(f"{sample_id}: Loose match improved to {len(mapped_interface)}")
                    
                    # Also try to keep BOTH if they are different? No, usually they should overlap.
                    if not mapped_interface and loose_mapped:
                        mapped_interface = loose_mapped
                             
                if mapped_interface:
                    io.set_structure(protein_structure)
                    io.save(str(output_pdb), InterfaceSelect(mapped_interface))
                    mapped_success = True
                    
                    # Save Pocket Atoms for this fragment
                    pocket_atoms_file = output_dir / f"{sample_id}_interface_pocket_atoms.pkl"
                    if pocket_atoms_full:
                        # Map pocket atoms to this interface fragment
                        interface_structure = Path(output_pdb)
                        # Re-parse to get fragment atoms
                        if interface_structure.exists():
                             p = PDBParser(QUIET=True)
                             fragment_struct = p.get_structure('fragment', str(interface_structure))
                             fragment_pocket_atoms = set()
                             for atom in fragment_struct.get_atoms():
                                 serial = atom.get_serial_number()
                                 if serial in pocket_atoms_full:
                                     fragment_pocket_atoms.add(serial)
                             with open(pocket_atoms_file, 'wb') as f_pkl:
                                 pickle.dump(fragment_pocket_atoms, f_pkl)
                    else:
                        # Empty set if no pockets
                        with open(pocket_atoms_file, 'wb') as f_pkl:
                             pickle.dump(set(), f_pkl)
                else:
                    # Log failure to map
                    # logger.warning(f"{sample_id}: Failed to map interface to minimized protein")
                    pass
                    
             except Exception as e:
                 # logger.error(f"{sample_id}: Error processing minimized file: {e}")
                 pass

        if not mapped_success:
            # Major issue: We wanted to use Minimized, but couldn't or file missing.
            # Should we fallback to AF3 Complex?
            # User wants consistency. Fallback to AF3 is better than failure, 
            # BUT AF3 is NOT minimized.
            # Let's log 'fallback_af3' in status.
            io.set_structure(complex_structure)
            io.save(str(output_pdb), InterfaceSelect(interface_residues))
            status_suffix = "_fallback_af3"
        else:
            status_suffix = ""
            
        # 4. Metrics
        json_path = cif_path.parent / f"{cif_path.stem.replace('_dna_complex', '_dna_complex_confidences')}.json"
        if not json_path.exists():
             json_path = cif_path.parent / f"{cif_path.stem}_confidences.json"
        
        metrics = read_confidence_metrics(json_path)
            
        return {
            'sample_id': sample_id,
            'uniprot_id': row['uniprot_id'],
            'interface_pdb': output_pdb.name,
            'dna_sequence': row['dna_sequence'],
            'kd_nm': row['kd_nm'],
            'iptm': metrics.get('iptm'),
            'ptm': metrics.get('ptm'),
            'ranking_score': metrics.get('ranking_score'),
            'status': 'success' + status_suffix
        }

    except Exception as e:
        return {'sample_id': sample_id, 'status': f'error: {str(e)}'}

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--mapping_csv', required=True)
    parser.add_argument('--complex_dir', required=True, help="Directory containing AF3 CIF files")
    parser.add_argument('--minimized_dir', required=True, help="Directory containing Minimized PDB files")
    parser.add_argument('--output_dir', required=True)
    parser.add_argument('--cutoff', type=float, default=10.0)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--sample_id', help="Process only one sample")
    args = parser.parse_args()
    
    complex_dir = Path(args.complex_dir)
    minimized_dir = Path(args.minimized_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    df = pd.read_csv(args.mapping_csv)
    if args.sample_id:
        logging.getLogger().setLevel(logging.DEBUG)
        df = df[df['sample_id'] == args.sample_id]
        logger.info(f"Filtered for sample_id: {args.sample_id}. Found {len(df)} rows.")

    logger.info(f"Loaded {len(df)} samples from mapping CSV")
    
    # Verify minimized dir works
    if not minimized_dir.exists():
        logger.error(f"Minimized directory not found: {minimized_dir}")
        return

    task_args = []
    for _, row in df.iterrows():
        task_args.append((row, complex_dir, minimized_dir, output_dir, args.cutoff))
        
    results = []
    
    if args.workers == 1:
        for task in tqdm(task_args):
            results.append(process_row(task))
    else:
        with Pool(args.workers) as pool:
            for result in tqdm(pool.imap_unordered(process_row, task_args), total=len(task_args)):
                results.append(result)
                
    # Save final metadata
    valid_results = [r for r in results if r.get('interface_pdb')]
    
    if valid_results:
        final_csv = output_dir.parent / "finetune_metadata.csv"
        pd.DataFrame(valid_results).to_csv(final_csv, index=False)
        logger.info(f"Saved {len(valid_results)} records to {final_csv}")
    
    # Stats
    success = sum(1 for r in results if 'success' in r.get('status', ''))
    fallback = sum(1 for r in results if 'fallback_af3' in r.get('status', ''))
    logger.info(f"Success (Minimized): {success - fallback}")
    logger.info(f"Fallback (AF3): {fallback}")
    logger.info(f"Errors: {len(results) - success}")

if __name__ == '__main__':
    main()
