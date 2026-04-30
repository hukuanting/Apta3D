"""
AptaFinetuneDataset - Real dataset for finetuning AptaGen-3D

Loads:
- Protein graphs from final_graphs/*.pt
- Metadata (dna_sequence, kd_nm, iptm) from finetune_metadata.csv
"""
import os
import torch
import pandas as pd
import numpy as np
from torch.utils.data import Dataset
from torch_geometric.data import Data
from pathlib import Path
import logging
import random

logger = logging.getLogger(__name__)

NUCLEIC_ACID_VOCAB = {
    '<pad>': 0, '<sos>': 1, '<eos>': 2, '<unk>': 3,
    'A': 4, 'C': 5, 'G': 6, 'T': 7, 'U': 8, 'N': 9
}

class AptamerAugmentation:
    """Strong augmentation for small-data finetuning."""
    
    def __init__(self,
                 coord_noise_std=0.1,
                 edge_dropout=0.1,
                 feature_mask_prob=0.15,
                 rot_prob=0.5,
                 trans_std=0.5,
                 esm2_dropout_prob=0.0,
                 esm2_dropout_mode='node',
                 esm2_scale=1.0,
                 physchem_noise_std=0.0,
                 physchem_dim=31,
                 esm2_dim=640,
                 seq_mutation_prob=0.0):
        self.coord_noise_std = coord_noise_std
        self.edge_dropout = edge_dropout
        self.feature_mask_prob = feature_mask_prob
        self.rot_prob = rot_prob
        self.trans_std = trans_std
        self.esm2_dropout_prob = esm2_dropout_prob
        self.esm2_dropout_mode = esm2_dropout_mode
        self.esm2_scale = esm2_scale
        self.physchem_noise_std = physchem_noise_std
        self.physchem_dim = physchem_dim
        self.esm2_dim = esm2_dim
        self.seq_mutation_prob = seq_mutation_prob
        self.complement = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'N': 'N'}
    
    def reverse_complement(self, seq):
        """DNA reverse complement - effectively doubles dataset."""
        return ''.join(self.complement.get(b, b) for b in reversed(seq))

    def augment_sequence(self, seq):
        if self.seq_mutation_prob <= 0:
            return seq
        bases = ['A', 'C', 'G', 'T']
        out = []
        for b in seq:
            if b in bases and random.random() < self.seq_mutation_prob:
                choices = [x for x in bases if x != b]
                out.append(random.choice(choices))
            else:
                out.append(b)
        return ''.join(out)

    def _random_rotation(self, pos):
        if pos is None or pos.numel() == 0:
            return pos
        if random.random() > self.rot_prob:
            return pos
        a = torch.randn(3, 3, device=pos.device)
        q, r = torch.linalg.qr(a)
        if torch.det(q) < 0:
            q[:, 0] = -q[:, 0]
        return pos @ q
    
    def augment_coords(self, pos):
        """Rotation + translation + noise."""
        if pos is None:
            return pos
        pos = self._random_rotation(pos)
        if self.trans_std > 0:
            shift = torch.randn(1, 3, device=pos.device) * self.trans_std
            pos = pos + shift
        if self.coord_noise_std > 0:
            noise = torch.randn_like(pos) * self.coord_noise_std
            pos = pos + noise
        return pos
    
    def augment_edges(self, edge_index, num_nodes):
        """Randomly drop edges."""
        if edge_index is not None and edge_index.numel() > 0 and self.edge_dropout > 0:
            mask = torch.rand(edge_index.size(1)) > self.edge_dropout
            return edge_index[:, mask]
        return edge_index
    
    def mask_features(self, x):
        """Randomly mask some node features."""
        if self.feature_mask_prob > 0:
            mask = torch.rand(x.size(0), 1) < self.feature_mask_prob
            x = x.clone()
            x[mask.expand_as(x)] = 0
        return x

    def apply_physchem_noise(self, x):
        if self.physchem_noise_std <= 0 or x is None:
            return x
        if x.size(1) >= self.physchem_dim:
            x = x.clone()
            noise = torch.randn_like(x[:, :self.physchem_dim]) * self.physchem_noise_std
            x[:, :self.physchem_dim] += noise
        return x

    def apply_esm2_dropout(self, x):
        if self.esm2_dropout_prob <= 0 or x is None:
            return x
        start = self.physchem_dim
        end = self.physchem_dim + self.esm2_dim
        if x.size(1) < end:
            return x
        x = x.clone()
        esm = x[:, start:end]
        if self.esm2_dropout_mode == 'feature':
            mask = torch.rand_like(esm) < self.esm2_dropout_prob
            esm[mask] = 0
        else:
            mask = (torch.rand(esm.size(0), 1, device=esm.device) < self.esm2_dropout_prob)
            esm = esm * (~mask)
        x[:, start:end] = esm
        return x

    def apply_esm2_scale(self, x):
        if x is None:
            return x
        if self.esm2_scale == 1.0:
            return x
        start = self.physchem_dim
        end = self.physchem_dim + self.esm2_dim
        if x.size(1) < end:
            return x
        x = x.clone()
        x[:, start:end] = x[:, start:end] * self.esm2_scale
        return x

    def apply_graph_augmentation(self, x, pos, edge_index):
        x = self.mask_features(x)
        x = self.apply_physchem_noise(x)
        x = self.apply_esm2_scale(x)
        x = self.apply_esm2_dropout(x)
        pos = self.augment_coords(pos)
        edge_index = self.augment_edges(edge_index, x.size(0))
        return x, pos, edge_index


class AptaFinetuneDataset(Dataset):
    """
    Finetuning dataset for AptaGen-3D.
    
    Args:
        graph_dir: Directory containing .pt graph files
        csv_file: Path to metadata CSV with sample_id, dna_sequence, kd_nm, iptm
        max_seq_len: Maximum aptamer sequence length
        augment: Whether to apply data augmentation
        use_reverse_complement: Whether to include reverse complement sequences
    """
    
    def __init__(self, graph_dir, csv_file, max_seq_len=150, 
                 augment=True, use_reverse_complement=True, augment_config=None):
        self.graph_dir = Path(graph_dir)
        self.max_seq_len = max_seq_len
        self.augment = augment
        self.use_reverse_complement = use_reverse_complement
        
        # Load metadata
        self.df = pd.read_csv(csv_file)
        
        # Build sample list
        self.samples = []
        for _, row in self.df.iterrows():
            sample_id = row['sample_id']
            graph_path = self.graph_dir / f"{sample_id}_interface.pt"
            
            if graph_path.exists():
                self.samples.append({
                    'sample_id': sample_id,
                    'graph_path': graph_path,
                    'dna_sequence': str(row['dna_sequence']),
                    'kd_nm': float(row['kd_nm']) if pd.notna(row['kd_nm']) else float('nan'),
                    'iptm': float(row['iptm']) if pd.notna(row['iptm']) else 0.5,
                    'sample_weight_cls': float(row['sample_weight_cls']) if 'sample_weight_cls' in row and pd.notna(row['sample_weight_cls']) else 1.0,
                    'sample_weight_kd': float(row['sample_weight_kd']) if 'sample_weight_kd' in row and pd.notna(row['sample_weight_kd']) else 1.0,
                    'source_group': str(row['source_group']) if 'source_group' in row and pd.notna(row['source_group']) else 'UNKNOWN',
                    'evidence_tier': str(row['evidence_tier']) if 'evidence_tier' in row and pd.notna(row['evidence_tier']) else 'C',
                    'is_rc': False  # Original sequence
                })
                
                # Add reverse complement as separate sample
                if use_reverse_complement:
                    self.samples.append({
                        'sample_id': sample_id,
                        'graph_path': graph_path,
                        'dna_sequence': self._reverse_complement(str(row['dna_sequence'])),
                        'kd_nm': float(row['kd_nm']) if pd.notna(row['kd_nm']) else float('nan'),
                        'iptm': float(row['iptm']) if pd.notna(row['iptm']) else 0.5,
                        'sample_weight_cls': float(row['sample_weight_cls']) if 'sample_weight_cls' in row and pd.notna(row['sample_weight_cls']) else 1.0,
                        'sample_weight_kd': float(row['sample_weight_kd']) if 'sample_weight_kd' in row and pd.notna(row['sample_weight_kd']) else 1.0,
                        'source_group': str(row['source_group']) if 'source_group' in row and pd.notna(row['source_group']) else 'UNKNOWN',
                        'evidence_tier': str(row['evidence_tier']) if 'evidence_tier' in row and pd.notna(row['evidence_tier']) else 'C',
                        'is_rc': True  # Reverse complement
                    })
        
        logger.info(f"Loaded {len(self.samples)} samples ({len(self.df)} original + RC)")
        
        # Augmentation
        if augment:
            augment_config = augment_config or {}
            self.augmenter = AptamerAugmentation(**augment_config)
        else:
            self.augmenter = None
        
        # Vocab
        self.vocab = NUCLEIC_ACID_VOCAB
    
    def _reverse_complement(self, seq):
        comp = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'N': 'N'}
        return ''.join(comp.get(b, b) for b in reversed(seq))
    
    def __len__(self):
        return len(self.samples)
    
    def __getitem__(self, idx):
        sample = self.samples[idx]
        
        # Load graph
        try:
            graph_data = torch.load(sample['graph_path'], weights_only=False)
        except Exception as e:
            logger.error(f"Failed to load graph: {sample['graph_path']}")
            logger.error(f"Error: {e}")
            raise e
        
        # Extract features
        x = graph_data['x']  # [num_atoms, 671]
        pos = graph_data.get('pos', None)
        
        # Build edge_index from positions if not present
        if 'edge_index' not in graph_data:
            edge_index = self._build_radius_graph(pos, radius=10.0)
        else:
            edge_index = graph_data['edge_index']
        
        # Apply augmentation (graph)
        if self.augmenter is not None:
            x, pos, edge_index = self.augmenter.apply_graph_augmentation(x, pos, edge_index)
        
        # Encode DNA sequence
        seq_str = sample['dna_sequence']
        if self.augmenter is not None:
            seq_str = self.augmenter.augment_sequence(seq_str)
        seq_indices = [self.vocab['<sos>']] + \
                      [self.vocab.get(c.upper(), self.vocab['N']) for c in seq_str] + \
                      [self.vocab['<eos>']]
        
        if len(seq_indices) > self.max_seq_len:
            seq_indices = seq_indices[:self.max_seq_len]
        else:
            seq_indices += [self.vocab['<pad>']] * (self.max_seq_len - len(seq_indices))
        
        tgt_seq = torch.tensor(seq_indices, dtype=torch.long)
        
        # Load structural coordinates (target_pos)
        struct_path = Path("data/finetune/processed/dna_structures") / f"{sample['sample_id']}.pt"
        if struct_path.exists():
            coords = torch.load(struct_path) # [N, 3]
            # Match tgt_seq: [SOS] + coords + [EOS] + [PAD]
            # Start with zeros for SOS
            tgt_pos = torch.zeros((self.max_seq_len, 3), dtype=torch.float)
            
            # Sequence started at index 1 due to <sos>
            seq_len = len(sample['dna_sequence'])
            available_coords = min(seq_len, coords.size(0), self.max_seq_len - 2)
            
            # Place coords after <sos>
            tgt_pos[1:1+available_coords] = coords[:available_coords]
            
            # The rest (including <sos>, <eos>, and <pad>) remain [0,0,0]
            # We will use a mask in the loss function to ignore non-coordinate tokens
            has_struct = torch.tensor(1.0, dtype=torch.float)
        else:
            tgt_pos = torch.zeros((self.max_seq_len, 3), dtype=torch.float)
            has_struct = torch.tensor(0.0, dtype=torch.float)

        # Kd supervision can be missing (e.g., structure-only RCSB rows).
        kd_nm = float(sample['kd_nm']) if sample['kd_nm'] is not None else float('nan')
        kd_available = float(np.isfinite(kd_nm) and kd_nm > 0.0)
        kd_log = np.log10(max(kd_nm, 0.01)) if kd_available > 0 else 0.0
        kd_weight = float(sample.get('sample_weight_kd', 1.0)) * kd_available
        cls_weight = float(sample.get('sample_weight_cls', 1.0))
        
        return {
            'x': x,
            'edge_index': edge_index,
            'pos': pos,
            'tgt_seq': tgt_seq,
            'tgt_pos': tgt_pos,
            'has_struct': has_struct,
            'kd_log': torch.tensor(kd_log, dtype=torch.float),
            'iptm': torch.tensor(sample['iptm'], dtype=torch.float),
            'kd_weight': torch.tensor(kd_weight, dtype=torch.float),
            'cls_weight': torch.tensor(cls_weight, dtype=torch.float),
            'kd_available': torch.tensor(kd_available, dtype=torch.float),
            'source_group': sample.get('source_group', 'UNKNOWN'),
            'evidence_tier': sample.get('evidence_tier', 'C'),
            'sample_id': sample['sample_id']
        }
    
    def _build_radius_graph(self, pos, radius=10.0, max_neighbors=32):
        """Build edges based on spatial proximity using numpy."""
        if pos is None:
            # Fallback: simple linear connections
            n = 100
            src = torch.arange(n-1)
            dst = torch.arange(1, n)
            edge_index = torch.stack([torch.cat([src, dst]), torch.cat([dst, src])])
            return edge_index
        
        # Use numpy for distance calculation (no torch-cluster needed)
        pos_np = pos.numpy() if isinstance(pos, torch.Tensor) else pos
        n = len(pos_np)
        
        # Compute pairwise distances
        src_list = []
        dst_list = []
        
        for i in range(n):
            dists = np.linalg.norm(pos_np - pos_np[i], axis=1)
            neighbors = np.where((dists < radius) & (dists > 0))[0]
            
            # Limit neighbors
            if len(neighbors) > max_neighbors:
                neighbors = neighbors[np.argsort(dists[neighbors])[:max_neighbors]]
            
            src_list.extend([i] * len(neighbors))
            dst_list.extend(neighbors.tolist())
        
        edge_index = torch.tensor([src_list, dst_list], dtype=torch.long)
        return edge_index


def finetune_collate_fn(batch):
    """Custom collate function for finetuning."""
    from torch_geometric.data import Batch
    
    # Separate graph data and other tensors
    graphs = []
    tgt_seqs = []
    tgt_poses = []
    has_structs = []
    kd_logs = []
    iptms = []
    kd_weights = []
    cls_weights = []
    kd_avails = []
    source_groups = []
    evidence_tiers = []
    sample_ids = []
    
    for item in batch:
        # Create PyG Data object
        data = Data(
            x=item['x'],
            edge_index=item['edge_index'],
            pos=item['pos']
        )
        graphs.append(data)
        tgt_seqs.append(item['tgt_seq'])
        tgt_poses.append(item['tgt_pos'])
        has_structs.append(item['has_struct'])
        kd_logs.append(item['kd_log'])
        iptms.append(item['iptm'])
        kd_weights.append(item.get('kd_weight', torch.tensor(1.0)))
        cls_weights.append(item.get('cls_weight', torch.tensor(1.0)))
        kd_avails.append(item.get('kd_available', torch.tensor(1.0)))
        source_groups.append(item.get('source_group', 'UNKNOWN'))
        evidence_tiers.append(item.get('evidence_tier', 'C'))
        sample_ids.append(item['sample_id'])
    
    # Batch graphs
    graph_batch = Batch.from_data_list(graphs)
    
    return {
        'x': graph_batch.x,
        'edge_index': graph_batch.edge_index,
        'batch': graph_batch.batch,
        'pos': graph_batch.pos,
        'tgt_seq': torch.stack(tgt_seqs),
        'tgt_pos': torch.stack(tgt_poses),
        'has_struct': torch.stack(has_structs),
        'kd_log': torch.stack(kd_logs),
        'iptm': torch.stack(iptms),
        'kd_weight': torch.stack(kd_weights),
        'cls_weight': torch.stack(cls_weights),
        'kd_available': torch.stack(kd_avails),
        'source_group': source_groups,
        'evidence_tier': evidence_tiers,
        'sample_ids': sample_ids
    }
