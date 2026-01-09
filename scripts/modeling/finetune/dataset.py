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

logger = logging.getLogger(__name__)

NUCLEIC_ACID_VOCAB = {
    '<pad>': 0, '<sos>': 1, '<eos>': 2, '<unk>': 3,
    'A': 4, 'C': 5, 'G': 6, 'T': 7, 'U': 8, 'N': 9
}

class AptamerAugmentation:
    """Data augmentation for aptamer sequences and protein graphs."""
    
    def __init__(self, coord_noise_std=0.1, edge_dropout=0.1, feature_mask_prob=0.15):
        self.coord_noise_std = coord_noise_std
        self.edge_dropout = edge_dropout
        self.feature_mask_prob = feature_mask_prob
        self.complement = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'N': 'N'}
    
    def reverse_complement(self, seq):
        """DNA reverse complement - effectively doubles dataset."""
        return ''.join(self.complement.get(b, b) for b in reversed(seq))
    
    def augment_coords(self, pos):
        """Add Gaussian noise to atom coordinates."""
        if pos is not None and self.coord_noise_std > 0:
            noise = torch.randn_like(pos) * self.coord_noise_std
            return pos + noise
        return pos
    
    def augment_edges(self, edge_index, num_nodes):
        """Randomly drop edges."""
        if edge_index is not None and self.edge_dropout > 0:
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
                 augment=True, use_reverse_complement=True):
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
                    'kd_nm': float(row['kd_nm']) if pd.notna(row['kd_nm']) else 100.0,
                    'iptm': float(row['iptm']) if pd.notna(row['iptm']) else 0.5,
                    'is_rc': False  # Original sequence
                })
                
                # Add reverse complement as separate sample
                if use_reverse_complement:
                    self.samples.append({
                        'sample_id': sample_id,
                        'graph_path': graph_path,
                        'dna_sequence': self._reverse_complement(str(row['dna_sequence'])),
                        'kd_nm': float(row['kd_nm']) if pd.notna(row['kd_nm']) else 100.0,
                        'iptm': float(row['iptm']) if pd.notna(row['iptm']) else 0.5,
                        'is_rc': True  # Reverse complement
                    })
        
        logger.info(f"Loaded {len(self.samples)} samples ({len(self.df)} original + RC)")
        
        # Augmentation
        self.augmenter = AptamerAugmentation() if augment else None
        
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
        
        # Apply augmentation
        if self.augmenter is not None:
            x = self.augmenter.mask_features(x)
            pos = self.augmenter.augment_coords(pos)
            edge_index = self.augmenter.augment_edges(edge_index, x.size(0))
        
        # Encode DNA sequence
        seq_str = sample['dna_sequence']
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

        # Kd: convert to log10 scale for regression
        kd_log = np.log10(max(sample['kd_nm'], 0.01))  # Avoid log(0)
        
        return {
            'x': x,
            'edge_index': edge_index,
            'pos': pos,
            'tgt_seq': tgt_seq,
            'tgt_pos': tgt_pos,
            'has_struct': has_struct,
            'kd_log': torch.tensor(kd_log, dtype=torch.float),
            'iptm': torch.tensor(sample['iptm'], dtype=torch.float),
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
        'sample_ids': sample_ids
    }
