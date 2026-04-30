"""
contrastive_dataset_v2.py - Enhanced Negative Sampling

Supports:
1. Intra-protein Hard Negatives (Sample-specific mapping)
2. Easy Negatives (Off-target pool)
"""

import torch
import random
import numpy as np
import pandas as pd
from pathlib import Path
from .dataset import AptaFinetuneDataset, NUCLEIC_ACID_VOCAB
from torch_geometric.data import Data, Batch

class ContrastiveFinetuneDatasetV2(AptaFinetuneDataset):
    def __init__(self, graph_dir, csv_file,
                 hard_neg_dir=None, hard_neg_csv=None,
                 max_seq_len=150, augment=True, use_reverse_complement=True,
                 hard_neg_prob=1.0, augment_config=None):
        super().__init__(graph_dir, csv_file, max_seq_len, augment, use_reverse_complement, augment_config=augment_config)
        self.hard_neg_prob = hard_neg_prob

        # 2. Hard Negatives Mapping (Sample-based)
        self.sample_to_hard_negs = {} # sample_id -> [list of neg_pts]
        if hard_neg_dir:
            h_dir = Path(hard_neg_dir)
            if h_dir.exists():
                all_hard_pts = list(h_dir.glob("*.pt"))
                for pt in all_hard_pts:
                    # Naming: {sample_id}_neg_{idx}.pt
                    parts = pt.stem.split('_neg_')
                    if len(parts) == 2:
                        s_id = parts[0]
                        if s_id not in self.sample_to_hard_negs:
                            self.sample_to_hard_negs[s_id] = []
                        self.sample_to_hard_negs[s_id].append(pt)
                print(f"Loaded {len(all_hard_pts)} intra-protein hard negatives for {len(self.sample_to_hard_negs)} samples.")

        if hard_neg_csv:
            csv_path = Path(hard_neg_csv)
            if csv_path.exists():
                df = pd.read_csv(csv_path)
                if 'sample_id' in df.columns and 'neg_graphs' in df.columns:
                    added = 0
                    for _, row in df.iterrows():
                        s_id = str(row['sample_id'])
                        negs = str(row['neg_graphs']).split(';') if pd.notna(row['neg_graphs']) else []
                        for n in negs:
                            if not n:
                                continue
                            p = Path(n)
                            if not p.exists():
                                continue
                            if s_id not in self.sample_to_hard_negs:
                                self.sample_to_hard_negs[s_id] = []
                            self.sample_to_hard_negs[s_id].append(p)
                            added += 1
                    print(f"Loaded {added} hard negatives from CSV for {len(self.sample_to_hard_negs)} samples.")

    def _get_neg_item(self, neg_pt, anchor_sample):
        try:
            data = torch.load(neg_pt)
            x = data['x']
            pos = data['pos']
            pos = pos - pos.mean(dim=0, keepdim=True)
            
            dist = torch.cdist(pos, pos)
            edge_index = torch.nonzero(dist < 10.0, as_tuple=False).t()
            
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
                'kd_weight': torch.tensor(0.0),
                'cls_weight': torch.tensor(1.0),
                'kd_available': torch.tensor(0.0),
                'source_group': 'NEGATIVE',
                'evidence_tier': 'NEG',
                'sample_id': f"NEG_{neg_pt.stem}"
            }
        except Exception as e:
            return None

    def _get_negative_data(self, anchor_sample):
        s_id = anchor_sample['sample_id']
        
        if s_id in self.sample_to_hard_negs and self.sample_to_hard_negs[s_id]:
            neg_pt = random.choice(self.sample_to_hard_negs[s_id])
            res = self._get_neg_item(neg_pt, anchor_sample)
            if res: return res
        
        return None

    def __getitem__(self, idx):
        anchor_data = super().__getitem__(idx)
        anchor_sample = self.samples[idx]
        neg_data = self._get_negative_data(anchor_sample)
        if neg_data is None:
            raise RuntimeError(f"No hard negative found for sample_id={anchor_sample['sample_id']}")
        return {'anchor': anchor_data, 'negative': neg_data}

def contrastive_collate_fn(batch):
    def process_list(items):
        graphs, seqs, pos, structs, kds, iptms = [], [], [], [], [], []
        kd_weights, cls_weights, kd_avails = [], [], []
        source_groups, evidence_tiers, sample_ids = [], [], []
        for it in items:
            graphs.append(Data(x=it['x'], edge_index=it['edge_index'], pos=it['pos']))
            seqs.append(it['tgt_seq'])
            pos.append(it['tgt_pos'])
            structs.append(it['has_struct'])
            kds.append(it['kd_log'])
            iptms.append(it['iptm'])
            kd_weights.append(it.get('kd_weight', torch.tensor(1.0)))
            cls_weights.append(it.get('cls_weight', torch.tensor(1.0)))
            kd_avails.append(it.get('kd_available', torch.tensor(1.0)))
            source_groups.append(it.get('source_group', 'UNKNOWN'))
            evidence_tiers.append(it.get('evidence_tier', 'C'))
            sample_ids.append(it.get('sample_id', 'UNKNOWN'))
        batched_graphs = Batch.from_data_list(graphs)
        return {
            'x': batched_graphs.x, 'edge_index': batched_graphs.edge_index,
            'batch': batched_graphs.batch, 'pos': batched_graphs.pos,
            'tgt_seq': torch.stack(seqs), 'tgt_pos': torch.stack(pos),
            'has_struct': torch.stack(structs), 'kd_log': torch.stack(kds),
            'iptm': torch.stack(iptms),
            'kd_weight': torch.stack(kd_weights),
            'cls_weight': torch.stack(cls_weights),
            'kd_available': torch.stack(kd_avails),
            'source_group': source_groups,
            'evidence_tier': evidence_tiers,
            'sample_ids': sample_ids,
        }
    return {
        'anchor': process_list([b['anchor'] for b in batch]),
        'negative': process_list([b['negative'] for b in batch])
    }
