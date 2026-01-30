"""
contrastive_dataset.py - SOTA Hybrid Negative Sampling Dataset

Supports dynamic sampling from:
1. Easy Negatives: Random patches from general off-target proteins (HSA, IgG, etc.)
2. Hard Negatives: Random patches from target-specific homolog proteins.
3. In-batch Negatives: Fallback to other random positive proteins.
"""

import torch
import random
import numpy as np
import pandas as pd
from pathlib import Path
from .dataset import AptaFinetuneDataset, NUCLEIC_ACID_VOCAB
from torch_geometric.data import Data, Batch

class ContrastiveFinetuneDataset(AptaFinetuneDataset):
    def __init__(self, graph_dir, csv_file, easy_neg_dir=None, 
                 hard_neg_dir=None, hard_neg_csv=None,
                 max_seq_len=150, augment=True, use_reverse_complement=True,
                 hard_neg_prob=0.7):
        """
        Args:
            easy_neg_dir: Directory with general negatives (patches).
            hard_neg_dir: Directory with target-specific hard negative patches.
            hard_neg_csv: CSV mapping target_uniprot_id to negative_uniprot_id.
            hard_neg_prob: Probability of picking hard neg over easy neg.
        """
        super().__init__(graph_dir, csv_file, max_seq_len, augment, use_reverse_complement)
        self.hard_neg_prob = hard_neg_prob
        
        # 1. Easy Negatives
        self.easy_neg_pool = []
        if easy_neg_dir:
            p = Path(easy_neg_dir)
            if p.exists():
                self.easy_neg_pool = list(p.glob("*.pt"))
                print(f"Loaded {len(self.easy_neg_pool)} easy negative patches.")

        # 2. Hard Negatives
        self.hard_neg_map = {} # target_uniprot -> [list of neg_patch_paths]
        if hard_neg_dir and hard_neg_csv:
            h_dir = Path(hard_neg_dir)
            h_csv = Path(hard_neg_csv)
            if h_dir.exists() and h_csv.exists():
                hn_df = pd.read_csv(h_csv)
                all_hard_pts = list(h_dir.glob("*.pt"))
                
                # Build lookup: target_uniprot -> [list of negative_uniprot]
                for _, row in hn_df.iterrows():
                    t_id = str(row['target_uniprot_id'])
                    n_id = str(row['negative_uniprot_id'])
                    
                    # Find all patches for this negative ID
                    matches = [pt for pt in all_hard_pts if n_id in pt.name]
                    if matches:
                        if t_id not in self.hard_neg_map:
                            self.hard_neg_map[t_id] = []
                        self.hard_neg_map[t_id].extend(matches)
                
                print(f"Loaded hard negative patches for {len(self.hard_neg_map)} target families.")

    def _get_neg_item(self, neg_pt, anchor_sample):
        """Helper to load a negative graph and pair it with anchor sequence."""
        try:
            data = torch.load(neg_pt)
            x = data['x']
            pos = data['pos']
            
            # --- GEOMETRIC NORMALIZATION: Center the protein graph ---
            pos = pos - pos.mean(dim=0, keepdim=True)
            
            edge_index = data.get('edge_index')
            if edge_index is None:
                # Basic radius graph fallback
                dist = torch.cdist(pos, pos)
                edge_index = torch.nonzero(dist < 10.0, as_tuple=False).t()
            
            # Use Anchor's DNA Sequence
            seq_str = anchor_sample['dna_sequence']
            seq_indices = [self.vocab['<sos>']] + \
                          [self.vocab.get(c.upper(), self.vocab['N']) for c in seq_str] + \
                          [self.vocab['<eos>']]
            
            if len(seq_indices) > self.max_seq_len:
                seq_indices = seq_indices[:self.max_seq_len]
            else:
                seq_indices += [self.vocab['<pad>']] * (self.max_seq_len - len(seq_indices))
            tgt_seq = torch.tensor(seq_indices, dtype=torch.long)
            
            return {
                'x': x, 'pos': pos, 'edge_index': edge_index,
                'tgt_seq': tgt_seq,
                'tgt_pos': torch.zeros((self.max_seq_len, 3)),
                'has_struct': torch.tensor(0.0),
                'kd_log': torch.tensor(0.0),
                'iptm': torch.tensor(0.0),
                'sample_id': f"NEG_{neg_pt.stem}"
            }
        except Exception as e:
            print(f"Failed to load negative graph {neg_pt}: {e}")
            return None

    def _get_negative_data(self, anchor_sample):
        """Dynamic hybrid sampling of negatives."""
        target_id = anchor_sample['sample_id'].split('_')[0]
        
        # 1. Decide: Hard or Easy?
        neg_pt = None
        if random.random() < self.hard_neg_prob and target_id in self.hard_neg_map:
            neg_pt = random.choice(self.hard_neg_map[target_id])
        
        # 2. Fallback to Easy Negative
        if neg_pt is None and self.easy_neg_pool:
            neg_pt = random.choice(self.easy_neg_pool)
            
        if neg_pt:
            neg_data = self._get_neg_item(neg_pt, anchor_sample)
            if neg_data: return neg_data
            
        # 3. Absolute Fallback: In-batch Random Positive
        while True:
            r_idx = random.randint(0, len(self.samples)-1)
            if self.samples[r_idx]['sample_id'].split('_')[0] != target_id:
                return super().__getitem__(r_idx)

    def __getitem__(self, idx):
        # 1. Get Anchor Data (Standard)
        anchor_data = super().__getitem__(idx)
        anchor_sample = self.samples[idx]
        target_id = anchor_sample['sample_id'].split('_')[0]
        
        # 2. Get Negative Data (Hybrid)
        neg_data = self._get_negative_data(anchor_sample)
        
        return {
            'anchor': anchor_data,
            'negative': neg_data
        }

def contrastive_collate_fn(batch):
    from torch_geometric.data import Batch
    
    def process_list(items, is_anchor=True):
        graphs, seqs, pos, structs, kds, iptms = [], [], [], [], [], []
        for it in items:
            graphs.append(Data(x=it['x'], edge_index=it['edge_index'], pos=it['pos']))
            seqs.append(it['tgt_seq'])
            pos.append(it['tgt_pos'])
            structs.append(it['has_struct'])
            kds.append(it['kd_log'])
            iptms.append(it['iptm'])
            
        batched_graphs = Batch.from_data_list(graphs)
        return {
            'x': batched_graphs.x,
            'edge_index': batched_graphs.edge_index,
            'batch': batched_graphs.batch,
            'pos': batched_graphs.pos,
            'tgt_seq': torch.stack(seqs),
            'tgt_pos': torch.stack(pos),
            'has_struct': torch.stack(structs),
            'kd_log': torch.stack(kds),
            'iptm': torch.stack(iptms)
        }

    return {
        'anchor': process_list([b['anchor'] for b in batch], is_anchor=True),
        'negative': process_list([b['negative'] for b in batch], is_anchor=False)
    }