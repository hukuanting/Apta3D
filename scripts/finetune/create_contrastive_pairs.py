"""
create_contrastive_pairs.py

Generates the training CSV for contrastive fine-tuning.
Pairs each positive sample (Aptamer-Target) with negative samples (Aptamer-Decoy).

Input:
- Positive Metadata: data/finetune/processed/finetune_metadata.csv
- Negative Metadata: data/finetune/negatives/negative_metadata.csv
- Negative Graphs Dir: data/finetune/negatives/processed/final_graphs

Output:
- data/finetune/processed/contrastive_pairs.csv
  Columns: anchor_id, positive_id, negative_id
"""

import pandas as pd
from pathlib import Path
import random
import logging

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

def main():
    root = Path("data/finetune")
    pos_csv = root / "processed/finetune_metadata.csv"
    neg_csv = root / "negatives/negative_metadata.csv"
    neg_graph_dir = root / "negatives/processed/final_graphs"
    output_csv = root / "processed/contrastive_pairs.csv"
    
    # Load Data
    if not pos_csv.exists():
        logger.error(f"Positive metadata not found: {pos_csv}")
        return
    
    df_pos = pd.read_csv(pos_csv)
    
    # Get available negative graphs
    # We only want to use negatives that actually have a graph file generated
    available_neg_graphs = list(neg_graph_dir.glob("*.pt"))
    available_neg_ids = [f.stem for f in available_neg_graphs]
    
    if not available_neg_ids:
        logger.error("No negative graphs found!")
        return
        
    logger.info(f"Found {len(df_pos)} positive samples.")
    logger.info(f"Found {len(available_neg_ids)} available negative graphs: {available_neg_ids}")
    
    pairs = []
    
    # Strategy: For each positive sample, assign 2 RANDOM negatives
    negatives_per_positive = 2
    
    for _, row in df_pos.iterrows():
        anchor_id = row['sample_id']
        positive_id = anchor_id 
        
        # Select negatives
        # Using random.sample to ensure we pick distinct negatives for each sample
        chosen_negs = random.sample(available_neg_ids, k=min(negatives_per_positive, len(available_neg_ids)))
        
        for neg_id in chosen_negs:
            pairs.append({
                'anchor_id': anchor_id,
                'positive_id': positive_id,
                'negative_id': neg_id,
                'dna_sequence': row['dna_sequence']
            })
            
    df_pairs = pd.DataFrame(pairs)
    df_pairs.to_csv(output_csv, index=False)
    logger.info(f"Generated {len(df_pairs)} contrastive pairs.")
    logger.info(f"Saved to {output_csv}")

if __name__ == "__main__":
    main()
