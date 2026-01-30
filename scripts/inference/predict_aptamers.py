"""
predict_aptamers.py - AptaGen-3D Inference & Design Script

Functionality:
1. Load fine-tuned model weights.
2. Load target protein graph.
3. Generate multiple candidate aptamers.
4. Rank candidates by Predicted Kd and Specificity Score.
"""

import os
import sys
import torch
import argparse
import logging
import pandas as pd
from pathlib import Path
from tqdm import tqdm
import torch.nn.functional as F

# Add project root to sys.path
sys.path.append(str(Path(__file__).resolve().parents[2]))

from scripts.modeling.core_models import AptaGen3DFinetune
from scripts.modeling.config import FinetuneConfig, ID_TO_NUCLEIC, NUCLEIC_ACID_VOCAB

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(message)s')
logger = logging.getLogger(__name__)

def decode_sequence(tokens):
    """Convert token IDs back to string."""
    seq = []
    for t in tokens:
        t_id = t.item()
        if t_id == NUCLEIC_ACID_VOCAB['<eos>']:
            break
        if t_id in ID_TO_NUCLEIC and t_id > 3: # Skip special tokens
            seq.append(ID_TO_NUCLEIC[t_id])
    return "".join(seq)

@torch.no_grad()
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--model_path', required=True, help="Path to best_finetune_model.pt")
    parser.add_argument('--graph_path', required=True, help="Protein graph (.pt) to design against")
    parser.add_argument('--num_samples', type=int, default=50, help="Total candidates to generate")
    parser.add_argument('--batch_size', type=int, default=5)
    parser.add_argument('--temperature', type=float, default=1.0)
    parser.add_argument('--top_p', type=float, default=0.9)
    parser.add_argument('--output_dir', default='results/designs')
    args = parser.parse_args()

    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load Model
    config = FinetuneConfig()
    model = AptaGen3DFinetune(config).to(device)
    logger.info(f"Loading weights from {args.model_path}")
    checkpoint = torch.load(args.model_path, map_location=device, weights_only=False)
    
    # Check if checkpoint is a dict or raw state_dict
    state_dict = checkpoint['model_state_dict'] if 'model_state_dict' in checkpoint else checkpoint
    model.load_state_dict(state_dict)
    model.eval()

    # 2. Load Protein Graph
    logger.info(f"Loading target protein: {args.graph_path}")
    graph = torch.load(args.graph_path)
    x = graph['x'].to(device)
    pos = graph['pos'].to(device)
    edge_index = graph.get('edge_index')
    if edge_index is None:
        # Fallback radius graph
        dist = torch.cdist(pos, pos)
        edge_index = torch.nonzero(dist < 10.0, as_tuple=False).t()
    edge_index = edge_index.to(device)
    batch_idx = torch.zeros(x.size(0), dtype=torch.long, device=device)

    # 3. Generation Loop
    results = []
    logger.info(f"Generating {args.num_samples} candidates...")
    
    for _ in tqdm(range(args.num_samples // args.batch_size)):
        # Generate tokens
        # We replicate the protein for batch processing
        # Note: model.generate in core_models handles single graph internally or needs expansion
        # To be safe and simple, we generate one by one or expand the batch
        
        # Expand protein graph for batch generation
        # (This is more efficient than a loop)
        x_b = x.repeat(args.batch_size, 1)
        pos_b = pos.repeat(args.batch_size, 1)
        # Correct batch vector
        batch_b = torch.cat([torch.full((x.size(0),), i, device=device) for i in range(args.batch_size)])
        # Shift edge_index
        edge_index_b = torch.cat([edge_index + i * x.size(0) for i in range(args.batch_size)], dim=1)

        tokens = model.generate(
            x_b, edge_index_b, batch_b, 
            max_len=100, 
            temperature=args.temperature,
            top_p=args.top_p
        )

        # 4. Re-score candidates for Kd and Distance
        # We need to run a forward pass with the generated sequences
        # Masking generated tokens for forward pass
        for b in range(args.batch_size):
            seq_tokens = tokens[b:b+1] # [1, L]
            seq_str = decode_sequence(seq_tokens[0])
            
            if not seq_str: continue
            
            # Prepare for forward pass
            input_tokens = seq_tokens[:, :-1]
            target_tokens = seq_tokens[:, 1:]
            
            # Forward pass to get Kd and Embedding
            # We use return_embedding=True to get the complex representation
            logits, _, embedding = model(
                x, edge_index, torch.zeros(x.size(0), dtype=torch.long, device=device),
                input_tokens, return_embedding=True
            )
            
            # Pool embedding for Kd prediction (matching training logic)
            node_counts = (input_tokens != 0).sum(dim=1, keepdim=True).clamp(min=1)
            pooled = embedding.sum(dim=1) / node_counts
            pred_kd = model.affinity_head(pooled).item()
            
            # Specificity Check: Distance between Aptamer and Target Protein
            vec_anchor = F.normalize(embedding.mean(dim=1), p=2, dim=1)
            prot_repr, mask_repr = model.protein_encoder(x, edge_index, torch.zeros(x.size(0), dtype=torch.long, device=device))
            vec_pos = F.normalize((prot_repr * mask_repr.unsqueeze(-1)).sum(dim=1) / mask_repr.sum(dim=1, keepdim=True), p=2, dim=1)
            
            dist = torch.norm(vec_anchor - vec_pos, p=2).item()
            
            results.append({
                'sequence': seq_str,
                'pred_kd_log': pred_kd,
                'affinity_nm': 10**pred_kd,
                'specificity_dist': dist,
                'length': len(seq_str)
            })

    # 5. Summary and Export
    df = pd.DataFrame(results)
    # Ranking Score: Combined (Lower Kd and Lower Dist are better)
    # We normalize them to 0-1 for ranking
    if not df.empty:
        df['rank_score'] = (df['pred_kd_log'] - df['pred_kd_log'].min()) / (df['pred_kd_log'].max() - df['pred_kd_log'].min() + 1e-6) + \
                           (df['specificity_dist'] - df['specificity_dist'].min()) / (df['specificity_dist'].max() - df['specificity_dist'].min() + 1e-6)
        
        df = df.sort_values('rank_score')
        
        target_name = Path(args.graph_path).stem
        output_file = output_dir / f"designed_aptamers_for_{target_name}.csv"
        df.to_csv(output_file, index=False)
        
        logger.info(f"\n>>> Design Complete for {target_name}")
        logger.info(f"Top Candidate: {df.iloc[0]['sequence']}")
        logger.info(f"Predicted Kd: {df.iloc[0]['affinity_nm']:.2f} nM")
        logger.info(f"Results saved to {output_file}")
    else:
        logger.warning("No sequences were successfully generated.")

if __name__ == '__main__':
    main()
