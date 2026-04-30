
"""
create_contrastive_pairs_v2.py

Generates the training CSV for contrastive fine-tuning.
Prioritizes Intra-protein Hard Negatives over random inter-protein negatives.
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
    
    # Hard Negatives (Intra-protein)
    hard_neg_csv = root / "negatives/hard_negatives/hard_negative_metadata.csv"
    hard_neg_graph_dir = root / "negatives/hard_negatives/processed/graphs"
    
    # Random Negatives (Inter-protein)
    random_neg_graph_dir = root / "negatives/processed/final_graphs"
    
    output_csv = root / "processed/contrastive_pairs_v2.csv"
    
    # 1. Load Positive Data
    if not pos_csv.exists():
        logger.error(f"Positive metadata not found: {pos_csv}")
        return
    df_pos = pd.read_csv(pos_csv)
    
    # 2. Load Hard Negatives
    hard_neg_lookup = {} # anchor_id -> list of neg_ids
    if hard_neg_csv.exists():
        df_hard = pd.read_csv(hard_neg_csv)
        # Verify graph exists
        for _, row in df_hard.iterrows():
            neg_id = row['negative_id']
            if (hard_neg_graph_dir / f"{neg_id}.pt").exists():
                anchor = row['anchor_id']
                if anchor not in hard_neg_lookup: hard_neg_lookup[anchor] = []
                hard_neg_lookup[anchor].append(neg_id)
        logger.info(f"Loaded {len(df_hard)} hard negatives for {len(hard_neg_lookup)} anchors.")
    else:
        logger.warning("Hard negative metadata not found. Using random only.")

    # 3. Load Random Negatives
    random_neg_ids = [f.stem for f in random_neg_graph_dir.glob("*.pt")]
    logger.info(f"Found {len(random_neg_ids)} random negatives.")
    
    pairs = []
    negatives_per_positive = 2
    
    hard_count = 0
    rand_count = 0
    
    for _, row in df_pos.iterrows():
        anchor_id = row['sample_id']
        positive_id = anchor_id
        
        # Select hard negatives first
        my_hard_negs = hard_neg_lookup.get(anchor_id, [])
        
        chosen_negs = []
        if my_hard_negs:
            # Pick up to negatives_per_positive from hard negatives
            count = min(len(my_hard_negs), negatives_per_positive)
            chosen_negs += random.sample(my_hard_negs, k=count)
            hard_count += count
            
        # Fill remaining with random negatives if needed
        if len(chosen_negs) < negatives_per_positive:
            needed = negatives_per_positive - len(chosen_negs)
            # Exclude hard negs if they are in random pool? (usually they are different folders)
            # Pick from random pool
            fillers = random.sample(random_neg_ids, k=needed)
            chosen_negs += fillers
            rand_count += needed
            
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
    logger.info(f"Hard Negatives: {hard_count}, Random Negatives: {rand_count}")
    logger.info(f"Saved to {output_csv}")

if __name__ == "__main__":
    main()
