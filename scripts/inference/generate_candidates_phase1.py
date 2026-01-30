"""
generate_candidates_phase1.py

Phase 1: In-Silico Clinical Trial (Generation & Specificity Screening)

Pipeline:
1. Generate: Produce candidate sequences using the Target Protein Graph.
2. Filter (Physics): GC content, Homopolymers.
3. Filter (Specificity): Contrastive scoring against a panel of Negative Proteins (HSA, IgG, etc.).

Metrics:
- Specificity Score = Dist(Aptamer, Negative_Min) - Dist(Aptamer, Target)
  (Positive score means Aptamer is closer to Target than to any Negative)
"""

import os
import sys
import torch
import argparse
import logging
import pandas as pd
import numpy as np
from pathlib import Path
from tqdm import tqdm
import re

# Add project root
sys.path.append(str(Path(__file__).resolve().parents[3]))

from scripts.modeling.core_models import AptaGen3DFinetune
from scripts.modeling.config import FinetuneConfig, NUCLEIC_ACID_VOCAB, ID_TO_NUCLEIC

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(message)s')
logger = logging.getLogger(__name__)

# --- Biophysical Checks ---

def check_gc_content(seq, min_gc=0.3, max_gc=0.75):
    if len(seq) == 0: return False
    gc = seq.count('G') + seq.count('C')
    ratio = gc / len(seq)
    return min_gc <= ratio <= max_gc

def check_homopolymers(seq, max_len=5):
    """Reject sequences with long runs of the same base (e.g. GGGGGG)."""
    for base in ['A', 'C', 'G', 'T']:
        if base * (max_len + 1) in seq:
            return False
    return True

def decode_tokens(tokens):
    seq = []
    for t in tokens:
        t = t.item()
        if t == NUCLEIC_ACID_VOCAB['<eos>']: break
        if t in ID_TO_NUCLEIC and t > 3: # Skip pad, sos, eos, unk
            seq.append(ID_TO_NUCLEIC[t])
    return "".join(seq)

# --- Model Wrapper ---

class SpecificityScreener:
    def __init__(self, model, target_graph, negative_graphs, device):
        self.model = model
        self.target_graph = target_graph
        self.negative_graphs = negative_graphs
        self.device = device
        
        # Pre-calculate Protein Embeddings to save compute
        self.target_emb = self._encode_protein(target_graph)
        self.neg_embs = [self._encode_protein(ng) for ng in negative_graphs]
        
    def _encode_protein(self, graph_data):
        x = graph_data['x'].to(self.device)
        edge_index = graph_data['edge_index'].to(self.device) # Assume pre-calculated or handle radius
        batch = torch.zeros(x.size(0), dtype=torch.long, device=self.device)
        
        # Need to reconstruct edge_index if missing (common in single .pt files)
        if edge_index is None:
             from torch_cluster import radius_graph
             pos = graph_data['pos'].to(self.device)
             edge_index = radius_graph(pos, r=10.0, max_num_neighbors=32)
        
        with torch.no_grad():
            prot_enc, mask = self.model.protein_encoder(x, edge_index, batch)
            # Global Average Pooling
            vec = (prot_enc * mask.unsqueeze(-1)).sum(dim=1) / mask.sum(dim=1, keepdim=True)
        return vec

    def score_sequence(self, seq_tokens):
        """
        Calculate distance to Target and all Negatives.
        """
        # Encode Aptamer (Anchor)
        # Note: We need a dummy graph to pass through the model's forward(), 
        # but since we want the Aptamer embedding, we can use the Target graph 
        # and just extract the decoder output.
        # Ideally, we should have a standalone Aptamer Encoder, but our model uses Cross-Attention.
        # So the Aptamer embedding IS context-dependent!
        
        # Wait! If Aptamer embedding is context-dependent, we must re-run 
        # the decoder for EACH protein (Target and all Negatives).
        # This is computationally expensive but necessary for "Induced Fit" simulation.
        
        # 1. Distance to Target
        dist_target = self._calc_distance(seq_tokens, self.target_graph)
        
        # 2. Distance to Negatives
        dists_neg = []
        for neg_graph in self.negative_graphs:
            d = self._calc_distance(seq_tokens, neg_graph)
            dists_neg.append(d)
            
        min_neg_dist = min(dists_neg) if dists_neg else float('inf')
        
        # Specificity Score: (Min_Neg_Dist - Target_Dist)
        # Positive score = Closer to Target than any Negative
        score = min_neg_dist - dist_target
        
        return score, dist_target, min_neg_dist

    def _calc_distance(self, seq_tokens, graph_data):
        """Run forward pass and calculate L2 distance between pooled embeddings."""
        x = graph_data['x'].to(self.device)
        pos = graph_data['pos'].to(self.device)
        edge_index = graph_data.get('edge_index')
        if edge_index is None:
             from torch_cluster import radius_graph
             edge_index = radius_graph(pos.to(self.device), r=10.0, max_num_neighbors=32)
        edge_index = edge_index.to(self.device)
        batch = torch.zeros(x.size(0), dtype=torch.long, device=self.device)
        
        # Prepare seq (Batch=1)
        seq_input = seq_tokens.unsqueeze(0).to(self.device) # [1, L]
        
        with torch.no_grad():
            # Get Anchor Embedding (Decoder Output)
            # return_embedding=True returns (logits, coords, embedding)
            _, _, anchor_emb = self.model(
                x, edge_index, batch, seq_input, return_embedding=True
            )
            vec_anchor = anchor_emb.mean(dim=1)
            
            # Get Protein Embedding
            prot_enc, mask = self.model.protein_encoder(x, edge_index, batch)
            vec_prot = (prot_enc * mask.unsqueeze(-1)).sum(dim=1) / mask.sum(dim=1, keepdim=True)
            
            # L2 Distance
            dist = torch.norm(vec_anchor - vec_prot, p=2)
            
        return dist.item()

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--model_path', required=True)
    parser.add_argument('--target_graph', required=True, help="Target protein .pt")
    parser.add_argument('--negative_dir', required=True, help="Directory of negative .pt files")
    parser.add_argument('--output_csv', default='results/phase1_candidates.csv')
    parser.add_argument('--num_generate', type=int, default=100)
    parser.add_argument('--batch_size', type=int, default=1) # Safer with 1 for complex logic
    args = parser.parse_args()
    
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    Path(args.output_csv).parent.mkdir(parents=True, exist_ok=True)
    
    # 1. Load Model
    config = FinetuneConfig()
    model = AptaGen3DFinetune(config).to(device)
    model.eval()
    
    logger.info(f"Loading model: {args.model_path}")
    checkpoint = torch.load(args.model_path, map_location=device, weights_only=False)
    if 'model_state_dict' in checkpoint:
        model.load_state_dict(checkpoint['model_state_dict'], strict=False)
    else:
        model.load_state_dict(checkpoint, strict=False)
        
    # 2. Load Data
    logger.info(f"Loading target: {Path(args.target_graph).name}")
    target_data = torch.load(args.target_graph)
    
    logger.info(f"Loading negatives from: {args.negative_dir}")
    neg_files = list(Path(args.negative_dir).glob("*.pt"))
    # Pick top 5 representative negatives to save time
    if len(neg_files) > 5:
        logger.info(f"Picking 5 random negatives from {len(neg_files)} available.")
        import random
        neg_files = random.sample(neg_files, 5)
    
    neg_data_list = []
    for f in neg_files:
        try:
            neg_data_list.append(torch.load(f))
        except: pass
        
    # 3. Initialize Screener
    screener = SpecificityScreener(model, target_data, neg_data_list, device)
    
    # 4. Generate & Screen
    candidates = []
    
    # Prepare generation inputs (Target)
    x = target_data['x'].to(device)
    pos = target_data['pos'].to(device)
    batch = torch.zeros(x.size(0), dtype=torch.long, device=device)
    if 'edge_index' in target_data:
        edge_index = target_data['edge_index'].to(device)
    else:
        from torch_cluster import radius_graph
        edge_index = radius_graph(pos, r=10.0, max_num_neighbors=32).to(device)
        
    logger.info("Starting Phase 1: Generation & Screening...")
    
    pbar = tqdm(total=args.num_generate)
    valid_count = 0
    
    while valid_count < args.num_generate:
        with torch.no_grad():
            # Generate
            tokens = model.generate(
                atom_x=x, edge_index=edge_index, batch=batch,
                max_len=60, temperature=1.0, top_p=0.9
            )
            
            # Clean tokens (remove SOS/EOS/PAD for checks)
            seq_tokens = tokens[0] # Single batch
            seq_str = decode_tokens(seq_tokens)
            
            # --- Filter 1: Biophysics ---
            if not check_gc_content(seq_str):
                continue
            if not check_homopolymers(seq_str):
                continue
                
            # --- Filter 2: Specificity ---
            # Re-convert str to tensor for scoring to ensure clean input
            # (or just use generated tokens trimmed)
            score, dist_pos, dist_neg = screener.score_sequence(seq_tokens)
            
            # Criteria: Must be closer to Target than to Negatives
            # We can be stricter: score > 0.1
            if score > 0.0:
                candidates.append({
                    'sequence': seq_str,
                    'length': len(seq_str),
                    'spec_score': score,
                    'dist_target': dist_pos,
                    'dist_negative_min': dist_neg,
                    'gc_content': (seq_str.count('G')+seq_str.count('C'))/len(seq_str)
                })
                valid_count += 1
                pbar.update(1)
                pbar.set_postfix({'last_score': f"{score:.3f}"})
                
    # 5. Save Results
    df = pd.DataFrame(candidates)
    # Sort by specificity score (High is good)
    df = df.sort_values('spec_score', ascending=False)
    
    df.to_csv(args.output_csv, index=False)
    logger.info(f"Phase 1 Complete. Saved {len(df)} candidates to {args.output_csv}")
    logger.info(f"Top Candidate Score: {df.iloc[0]['spec_score']:.4f}")

if __name__ == "__main__":
    main()
