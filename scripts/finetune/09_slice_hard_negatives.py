
"""
09_slice_hard_negatives.py

Slices Hard Negative subgraphs from Full Protein Graphs.
"""

import os
import sys
import pandas as pd
import torch
from pathlib import Path
from tqdm import tqdm
from Bio.PDB import PDBParser
import logging

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

def main():
    metadata_csv = Path('data/finetune/negatives/hard_negatives/hard_negative_metadata.csv')
    pocket_pdb_dir = Path('data/finetune/negatives/hard_negatives/pockets')
    full_graphs_dir = Path('data/finetune/processed/full_protein_features/graphs')
    output_dir = Path('data/finetune/negatives/hard_negatives/processed/graphs')
    output_dir.mkdir(parents=True, exist_ok=True)
    
    if not metadata_csv.exists():
        logger.error("Metadata not found!")
        return
        
    df = pd.read_csv(metadata_csv)
    
    # Mapping of UniProt to Full Graph path (handle case insensitivity)
    full_graphs = list(full_graphs_dir.glob("*.pt"))
    uniprot_to_graph = {}
    for g in full_graphs:
        # e.g. a0a3z2p2h8_minimized.pt -> a0a3z2p2h8
        u_id = g.stem.lower().replace("_minimized", "").replace("af-", "").replace("smr-", "")
        uniprot_to_graph[u_id] = g

    parser = PDBParser(QUIET=True)
    
    success_count = 0
    for _, row in tqdm(df.iterrows(), total=len(df), desc="Slicing Hard Negatives"):
        anchor_id = row['anchor_id']
        neg_id = row['negative_id']
        neg_pdb_name = row['negative_pdb']
        
        # Get UniProt ID from anchor_id (assuming anchor_id starts with UniProt or we use metadata)
        # Actually, let's use the uniprot_id from the original finetune_metadata if possible.
        # But we can try to guess from anchor_id. 
        # Better: we know which full graph to use by checking which one contains the atoms.
        # Let's try to match the negative_pdb to a full protein stem.
        # negative_pdb name is like A0A3Z2P2H8_211_neg_pocket1.pdb
        u_id_guess = neg_pdb_name.split('_')[0].lower()
        
        graph_path = uniprot_to_graph.get(u_id_guess)
        if not graph_path:
            # Try finding by looking at the filename
            for u_id, path in uniprot_to_graph.items():
                if u_id in neg_pdb_name.lower():
                    graph_path = path
                    break
        
        if not graph_path:
            continue
            
        # Load Full Graph
        full_data = torch.load(graph_path)
        full_meta = full_data['metadata'] # list of {'res_id': ..., 'atom_name': ..., 'serial': ...}
        
        # Create lookup: (res_id, atom_name) -> index
        lookup = {}
        for idx, m in enumerate(full_meta):
            key = (tuple(m['res_id']), m['atom_name'])
            lookup[key] = idx
            
        # Parse Negative PDB to get required atoms
        neg_pdb_path = pocket_pdb_dir / neg_pdb_name
        try:
            struct = parser.get_structure('n', str(neg_pdb_path))
            indices = []
            for atom in struct.get_atoms():
                res = atom.get_parent()
                key = (res.id, atom.name)
                if key in lookup:
                    indices.append(lookup[key])
            
            if not indices:
                logger.warning(f"No atoms matched for {neg_id}")
                continue
                
            # Slice Graph
            indices = torch.tensor(indices, dtype=torch.long)
            neg_data = {
                'x': full_data['x'][indices],
                'pos': full_data['pos'][indices]
            }
            
            torch.save(neg_data, output_dir / f"{neg_id}.pt")
            success_count += 1
            
        except Exception as e:
            logger.error(f"Failed to slice {neg_id}: {e}")
            
    logger.info(f"Successfully sliced {success_count} hard negative graphs.")

if __name__ == "__main__":
    main()
