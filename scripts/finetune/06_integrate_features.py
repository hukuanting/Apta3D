
"""
04_integrate_features.py

整合 Structural Features (Graph) 與 Sequence Features (ESM-2)。
將 ESM-2 embedding 映射到 Interface Graph 的原子上。

輸入:
  - Graphs: data/finetune/processed/features/graphs/*.pt
  - ESM2: data/finetune/processed/esm2/*.pt
  - Interface PDBs: data/finetune/processed/interfaces/*.pdb
  - Full Proteins: data/finetune/protein_structures/*.pdb

輸出:
  - data/finetune/processed/final_graphs/*.pt
"""

import os
import argparse
import logging
import torch
import numpy as np
from pathlib import Path
from tqdm import tqdm
from Bio.PDB import PDBParser, MMCIFParser
from Bio.SeqUtils import seq1
from collections import defaultdict
import warnings

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)
warnings.filterwarnings('ignore')

STANDARD_AA = set('ACDEFGHIKLMNPQRSTVWY')
TARGET_ESM_DIM = 640 # ESM2 t30 dim (matches pretrain 31+640=671)

def extract_chain_residues(pdb_file):
    """
    Extract dict[chain_id] -> list of residues with seq_idx.
    """
    file_path = Path(pdb_file)
    if file_path.suffix.lower() == '.cif':
        parser = MMCIFParser(QUIET=True)
    else:
        parser = PDBParser(QUIET=True)
        
    try:
        structure = parser.get_structure('protein', str(pdb_file))
    except:
        return {}, 0
        
    chain_data = defaultdict(list)
    seq_idx = 0
    
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.id[0] == ' ':
                    resname = residue.get_resname().strip()
                    try:
                        aa = seq1(resname)
                        if aa in STANDARD_AA:
                            chain_data[chain.id].append({
                                'resnum': residue.id[1],
                                'icode': residue.id[2].strip(),
                                'aa': aa,
                                'atoms': list(residue.get_atoms()),
                                'seq_idx': seq_idx
                            })
                            seq_idx += 1
                    except:
                        pass
    return chain_data, seq_idx

def build_chain_lookup(chain_data):
    """(chain_id, resnum) -> seq_idx"""
    lookup = {}
    for chain_id, residues in chain_data.items():
        for res in residues:
            key = (chain_id, res['resnum'])
            lookup[key] = res['seq_idx']
    return lookup

def standardize_esm_dim(embedding, target_dim=TARGET_ESM_DIM):
    if embedding is None: return None
    current_dim = embedding.shape[-1]
    if current_dim == target_dim:
        return embedding
    elif current_dim > target_dim:
        return embedding[..., :target_dim]
    else:
        padding = torch.zeros(*embedding.shape[:-1], target_dim - current_dim)
        return torch.cat([embedding, padding], dim=-1)

def process_single(args):
    graph_file, interface_dir, protein_dir, esm2_dir, output_dir, complex_dir, minimized_dir = args
    
    stem = graph_file.stem # e.g. P12345_12_interface
    output_file = output_dir / f"{stem}.pt"
    
    if output_file.exists():
        return 'skipped'
        
    # Parse ID
    # Filename format: {uniprot}_{index}_interface.pt
    # But ESM2 is stored as {uniprot}_esm2.pt (or PDB ID)
    parts = stem.split('_')
    uniprot_id = parts[0]
    
    # Load Graph
    try:
        graph_data = torch.load(graph_file)
        physical_features = graph_data['x']
        positions = graph_data['pos']
        dna_backbone_pos = graph_data.get('dna_backbone_pos') # NEW
        num_atoms = physical_features.shape[0]
    except Exception as e:
        return f"error_load_graph: {e}"
        
    # Load ESM2
    # Try finding ESM2 file
    esm2_file = esm2_dir / f"{uniprot_id}_esm2.pt"
    
    # Enhanced matching for negative samples (which have complex names)
    if not esm2_file.exists():
        # Try matching any part of the stem to an existing ESM2 file
        for part in parts:
            candidate = esm2_dir / f"{part}_esm2.pt"
            if candidate.exists():
                esm2_file = candidate
                uniprot_id = part # Update ID to match
                break
    
    # Also define protein structure file to look for
    protein_file = None
    
    # Handle prefixes like AF-, SMR-
    # We need to find the raw protein file that matches this Sample
    # In `finetune_metadata_mapping.csv`, we have `structure_filename`
    # But here we only have filename stem.
    # Let's try flexible matching for ESM2 and Protein File
    
    if not esm2_file.exists():
        # Try looking for file that *ends* with {uniprot_id}_esm2.pt ?
        # Or look into directory
        matches = list(esm2_dir.glob(f"*{uniprot_id}*_esm2.pt"))
        if matches:
            esm2_file = matches[0]
            # Assumed corresponding protein file also has similar name
            # e.g. AF-P12345-F1-model_v4.pdb
            # The ESM2 file stores 'source_file' name inside!
        else:
            return f"error_no_esm2 for {uniprot_id}"
            
    try:
        esm2_data = torch.load(esm2_file)
        esm2_emb = standardize_esm_dim(esm2_data['embedding'], TARGET_ESM_DIM)
        source_filename = esm2_data['sequence'] # Wait, it stores sequence string, but also source_file name?
        source_file_name = esm2_data.get('source_file')
        
        if source_file_name:
             # Try search in minimized_dir first, then complex_dir, then protein_dir
             search_dirs = [minimized_dir, complex_dir, protein_dir]
             for d in search_dirs:
                 if d and (d / source_file_name).exists():
                     protein_file = d / source_file_name
                     break
             
             if not protein_file:
                 # Try with stem + .pdb if orig was .cif but we minimized it
                 stem_name = Path(source_file_name).stem
                 if (minimized_dir / f"{stem_name}_minimized.pdb").exists():
                     protein_file = minimized_dir / f"{stem_name}_minimized.pdb"
                     
        if not protein_file or not protein_file.exists():
             # Fallback guess: UniProt ID in any of the dirs
             for d in [minimized_dir, protein_dir, complex_dir]:
                if not d: continue
                matches = list(d.glob(f"*{uniprot_id}*.pdb")) + list(d.glob(f"*{uniprot_id}*.cif"))
                if matches:
                    protein_file = matches[0]
                    break
             
             if not protein_file:
                return f"error_no_protein_file for {uniprot_id}"
                
    except Exception as e:
        return f"error_load_esm2: {e}"

    # Build chain lookup from Full Protein
    full_chain_data, full_seq_len = extract_chain_residues(protein_file)
    if not full_chain_data:
        return "error_parse_protein"
        
    chain_lookup = build_chain_lookup(full_chain_data)
    
    # Load Interface PDB to map atoms
    interface_pdb = interface_dir / f"{stem}.pdb" # The stem is P12345_12_interface
    # Wait, 02_extract_features input was `_interface.pdb`, output graph is `_interface.pt` usually?
    # Let's check stem.
    # If graph is `P00698_154_interface.pt`, then pdb is `P00698_154_interface.pdb`
    if not interface_pdb.exists():
        return f"error_no_interface_pdb {interface_pdb}"
        
    interface_chain_data, _ = extract_chain_residues(interface_pdb)
    if not interface_chain_data:
        return "error_parse_interface"
        
    # Map ESM2 to Atoms
    esm2_features_list = []
    
    # We iterate atoms in order appearing in Interface PDB (which should match Graph Node Order)
    # Graph order comes from `atoms_orig = list(struct_orig.get_atoms())` in 02 script
    
    # To ensure synchronization, we re-parse interface in exactly same way
    parser = PDBParser(QUIET=True)
    try:
        struct_int = parser.get_structure('int', str(interface_pdb))
    except Exception as e:
        return f"error_parse_interface: {e}"
        
    all_atoms = list(struct_int.get_atoms())
    # Identify heavy atoms (H often removed by APBS/PDB2PQR during feature extraction)
    heavy_atoms = [a for a in all_atoms if a.element.strip().upper() != 'H' and not a.get_name().strip().startswith('H')]
    
    if len(all_atoms) == num_atoms:
        atoms_int = all_atoms
    elif len(heavy_atoms) == num_atoms:
        atoms_int = heavy_atoms
    else:
        # Final mismatch report
        return f"error_atom_mismatch {len(all_atoms)}(all)/{len(heavy_atoms)}(heavy) vs {num_atoms}"
        
    res_esm_map = {} # (chain, resnum) -> embedding
    
    # Pre-fetch embeddings
    for chain_id, residues in interface_chain_data.items():
        for res in residues:
            key = (chain_id, res['resnum'])
            # Strategy:
            # 1. Try exact match (Chain ID + Res Num)
            # 2. If fail, maybe Interface has different Chain ID than Full Structure?
            #    Usually AF3 and Full Structure might differ in Chain ID.
            #    But here inputs are from `protein_structures` (pure PDB).
            #    If `01_extract_interface` preserved Chain IDs from Pure PDB, we are good.
            #    If it mapped to Pure PDB, it preserved Chain IDs.
            #    If it used Fallback (Complex), Chain IDs might be A, B...
            
            # Look up
            esm_idx = chain_lookup.get(key)
            
            # If chain mismatch (Fallback case), try ignoring chain?
            # Or try mapping Chain A in Interface to Chain A in Protein
            
            if esm_idx is not None and esm_idx < esm2_emb.shape[0]:
                res_esm_map[key] = esm2_emb[esm_idx]
            else:
                # Fallback: Zero
                res_esm_map[key] = torch.zeros(TARGET_ESM_DIM)
                
    # Assign to atoms
    for atom in atoms_int:
        res = atom.get_parent()
        key = (res.get_parent().id, res.id[1]) # Chain ID, Res Num
        
        # If not in map (maybe residue not extracted in extract logic?), use zero
        emb = res_esm_map.get(key)
        if emb is None:
             # Try fallback: look for residue in full protein with same number, ignoring chain if single chain
             if len(full_chain_data) == 1:
                 single_chain = list(full_chain_data.keys())[0]
                 key_alt = (single_chain, res.id[1])
                 idx = chain_lookup.get(key_alt)
                 if idx is not None:
                     emb = esm2_emb[idx]
        
        if emb is None:
            emb = torch.zeros(TARGET_ESM_DIM)
            
        esm2_features_list.append(emb)
        
    esm2_features = torch.stack(esm2_features_list)
    
    # Combine
    combined_features = torch.cat([physical_features, esm2_features], dim=-1)
    
    final_data = {
        'x': combined_features,
        'pos': positions,
        's_p': esm2_features, # Keeping separate just in case
        'sample_id': stem
    }
    
    if dna_backbone_pos is not None:
        final_data['dna_backbone_pos'] = dna_backbone_pos
    
    torch.save(final_data, output_file)
    return 'success'

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--graph_dir', required=True)
    parser.add_argument('--esm2_dir', required=True)
    parser.add_argument('--interface_dir', required=True)
    parser.add_argument('--protein_dir', required=True, help="Original protein structures dir")
    parser.add_argument('--complex_dir', required=True, help="AF3 complexes dir")
    parser.add_argument('--minimized_dir', required=True, help="Minimized proteins dir")
    parser.add_argument('--output_dir', required=True)
    args = parser.parse_args()
    
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    graph_files = list(Path(args.graph_dir).glob('*.pt'))
    logger.info(f"Processing {len(graph_files)} graphs")
    
    # Prepare common args
    interface_dir = Path(args.interface_dir)
    protein_dir = Path(args.protein_dir)
    esm2_dir = Path(args.esm2_dir)
    complex_dir = Path(args.complex_dir)
    minimized_dir = Path(args.minimized_dir)
    
    stats = defaultdict(int)
    
    for f in tqdm(graph_files):
        res = process_single((f, interface_dir, protein_dir, esm2_dir, output_dir, complex_dir, minimized_dir))
        stats[res.split(':')[0]] += 1
        if res.startswith('error'):
            logger.debug(f"{f.name}: {res}")
            
    logger.info("Integration Complete")
    for k, v in stats.items():
        logger.info(f"  {k}: {v}")

if __name__ == '__main__':
    main()
