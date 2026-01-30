"""
dataset.py - Dataset for AptaGen-3D Pretraining

Loads integrated graph data (671-dim) and DNA sequences for training.
"""

import torch
from torch.utils.data import Dataset
from torch_geometric.data import Data, Batch
from pathlib import Path
import pandas as pd
import numpy as np
import logging

from .config import NUCLEIC_ACID_VOCAB

logger = logging.getLogger(__name__)


def gaussian_rbf(inputs, lower=0.0, upper=20.0, num_rbf=32):
    """Compute Gaussian Radial Basis Function features."""
    mu = torch.linspace(lower, upper, num_rbf, device=inputs.device)
    sigma = (upper - lower) / num_rbf
    return torch.exp(-((inputs.unsqueeze(-1) - mu) / sigma) ** 2)


class PretrainDataset(Dataset):
    """
    Dataset for pretraining on protein-DNA pairs.
    
    Loads:
    - Integrated graph data (Physical + ESM-2 features)
    - DNA sequences from CSV
    
    Features:
    - Curriculum learning support (filter by atom count and sequence length)
    - Efficient caching of metadata for phase transitions
    
    Returns:
    - Graph data for protein
    - Tokenized DNA sequence
    """
    
    def __init__(self, graph_dir, dna_csv, max_seq_len=100, k_neighbors=30,
                 max_atoms=None, min_seq_len=None, cache_metadata=True):
        """
        Args:
            graph_dir: Directory containing .pt graph files
            dna_csv: Path to DNA sequences CSV (columns: pdb_id, chain_id, sequence)
            max_seq_len: Maximum DNA sequence length
            k_neighbors: Number of neighbors for KNN graph construction
            max_atoms: Maximum number of atoms (for filtering large proteins)
            min_seq_len: Minimum DNA sequence length (for filtering)
            cache_metadata: Whether to cache atom counts for curriculum learning
        """
        self.graph_dir = Path(graph_dir)
        self.max_seq_len = max_seq_len
        self.k_neighbors = k_neighbors
        self.vocab = NUCLEIC_ACID_VOCAB
        self.max_atoms = max_atoms
        self.min_seq_len = min_seq_len or 1
        
        # Load DNA sequences
        self.dna_df = pd.read_csv(dna_csv)
        logger.info(f"Loaded {len(self.dna_df)} DNA sequences from {dna_csv}")
        
        # Build mapping: (pdb_id, chain_id) -> sequence and length
        self.dna_map = {}
        self.dna_len_map = {}
        for _, row in self.dna_df.iterrows():
            key = (row['pdb_id'], row['chain_id'])
            self.dna_map[key] = row['sequence']
            self.dna_len_map[key] = len(row['sequence'])
        
        # Collect valid graph files with metadata
        self.all_samples = []  # Full list for curriculum transitions
        self.samples = []      # Current active samples
        graph_files = list(self.graph_dir.glob('*.pt'))
        
        skipped_no_dna = 0
        skipped_too_short = 0
        
        for gf in graph_files:
            # Parse: {pdb_id}_{chain_id}.pt
            stem = gf.stem
            parts = stem.split('_')
            if len(parts) >= 2:
                pdb_id = parts[0]
                chain_id = parts[1]
                
                key = (pdb_id, chain_id)
                if key not in self.dna_map:
                    skipped_no_dna += 1
                    continue
                
                dna_seq = self.dna_map[key]
                seq_len = len(dna_seq)
                
                # Filter by minimum sequence length
                if seq_len < self.min_seq_len:
                    skipped_too_short += 1
                    continue
                
                # Cache metadata for curriculum learning
                sample = {
                    'graph_file': gf,
                    'pdb_id': pdb_id,
                    'chain_id': chain_id,
                    'dna_seq': dna_seq,
                    'seq_len': seq_len,
                    'atom_count': None  # Will be loaded lazily or during first access
                }
                self.all_samples.append(sample)
        
        logger.info(f"Found {len(self.all_samples)} potential samples")
        logger.info(f"Skipped {skipped_no_dna} files (no matching DNA)")
        logger.info(f"Skipped {skipped_too_short} files (sequence too short)")
        
        # Cache atom counts if enabled (for curriculum learning)
        if cache_metadata and len(self.all_samples) > 0:
            self._cache_atom_counts()
        
        # Apply initial filtering
        self._apply_filters()
        
        logger.info(f"Active samples after filtering: {len(self.samples)}")
    
    def _cache_atom_counts(self):
        """Cache atom counts for all samples (for curriculum learning)."""
        logger.info("Caching atom counts for curriculum learning...")
        for i, sample in enumerate(self.all_samples):
            if sample['atom_count'] is None:
                try:
                    graph_data = torch.load(sample['graph_file'], map_location='cpu')
                    sample['atom_count'] = graph_data['x'].shape[0]
                except Exception as e:
                    logger.warning(f"Failed to load {sample['graph_file']}: {e}")
                    sample['atom_count'] = float('inf')  # Will be filtered out
            
            if (i + 1) % 5000 == 0:
                logger.info(f"  Cached {i + 1}/{len(self.all_samples)} samples")
        
        logger.info("Atom count caching complete")
    
    def _apply_filters(self):
        """Apply current filters to create active sample list."""
        self.samples = []
        for sample in self.all_samples:
            # Check atom count filter
            if self.max_atoms is not None and sample['atom_count'] is not None:
                if sample['atom_count'] > self.max_atoms:
                    continue
            
            # Check sequence length filter
            if sample['seq_len'] > self.max_seq_len:
                continue
            
            self.samples.append(sample)
    
    def update_curriculum(self, max_atoms=None, max_seq_len=None):
        """Update filters for curriculum learning phase transition."""
        if max_atoms is not None:
            self.max_atoms = max_atoms
        if max_seq_len is not None:
            self.max_seq_len = max_seq_len
        
        self._apply_filters()
        logger.info(f"Curriculum updated: max_atoms={self.max_atoms}, max_seq_len={self.max_seq_len}")
        logger.info(f"Active samples: {len(self.samples)}")
        return len(self.samples)
    
    def get_statistics(self):
        """Get dataset statistics for monitoring."""
        if not self.samples:
            return {}
        
        atom_counts = [s['atom_count'] for s in self.samples if s['atom_count']]
        seq_lens = [s['seq_len'] for s in self.samples]
        
        return {
            'num_samples': len(self.samples),
            'avg_atoms': np.mean(atom_counts) if atom_counts else 0,
            'max_atoms': max(atom_counts) if atom_counts else 0,
            'avg_seq_len': np.mean(seq_lens),
            'max_seq_len': max(seq_lens)
        }
    
    def tokenize_sequence(self, sequence):
        """Convert DNA sequence to token IDs."""
        # Add SOS and EOS
        tokens = [self.vocab['<sos>']]
        
        for nt in sequence[:self.max_seq_len - 2]:  # Leave room for SOS and EOS
            tokens.append(self.vocab.get(nt.upper(), self.vocab['<unk>']))
        
        tokens.append(self.vocab['<eos>'])
        
        # Pad to max length
        padding_len = self.max_seq_len - len(tokens)
        tokens.extend([self.vocab['<pad>']] * padding_len)
        
        return torch.tensor(tokens, dtype=torch.long)
    
    def build_knn_edges(self, positions, k=None):
        """Build KNN graph edges from atom positions."""
        k = k or self.k_neighbors
        n = positions.shape[0]
        k = min(k, n - 1)  # Can't have more neighbors than atoms
        
        if k <= 0:
            return torch.zeros(2, 0, dtype=torch.long)
        
        # Compute pairwise distances
        dists = torch.cdist(positions, positions)
        
        # Get k nearest neighbors for each node
        _, indices = torch.topk(dists, k + 1, largest=False, dim=1)  # +1 for self
        
        # Build edge index (exclude self-loops)
        edge_list = []
        for i in range(n):
            for j in indices[i, 1:]:  # Skip first (self)
                edge_list.append([i, j.item()])
        
        edge_index = torch.tensor(edge_list, dtype=torch.long).t().contiguous()
        return edge_index
    
    def __len__(self):
        return len(self.samples)
    
    def __getitem__(self, idx):
        sample = self.samples[idx]
        
        # Load graph data
        graph_data = torch.load(sample['graph_file'])
        
        x = graph_data['x']  # [num_atoms, 671]
        pos = graph_data['pos']  # [num_atoms, 3]
        
        # --- GEOMETRIC NORMALIZATION: Center the protein graph at (0,0,0) ---
        pos = pos - pos.mean(dim=0, keepdim=True)
        
        # Build edges from positions
        edge_index = self.build_knn_edges(pos)
        
        # Calculate edge distances and features
        row, col = edge_index
        dist = (pos[row] - pos[col]).norm(dim=-1)
        edge_attr = gaussian_rbf(dist, num_rbf=32)  # [num_edges, 32]
        
        # Tokenize DNA
        dna_tokens = self.tokenize_sequence(sample['dna_seq'])
        
        # Create padding mask (True = padding)
        padding_mask = (dna_tokens == self.vocab['<pad>'])
        
        # Extract DNA 3D structure coordinates (if available)
        # Try to get DNA coordinates from graph_data, or set to None
        dna_pos = None
        has_dna_structure = False
        
        if 'dna_pos' in graph_data:
            # DNA coordinates are stored in graph file
            dna_pos = graph_data['dna_pos']  # [num_dna_atoms, 3]
            has_dna_structure = True
        elif 'dna_backbone_pos' in graph_data:
            # Alternative: backbone coordinates only
            dna_pos = graph_data['dna_backbone_pos']  # [seq_len, 3] - one per nucleotide
            has_dna_structure = True
        
        # If DNA structure is available, align it with sequence length
        if has_dna_structure and dna_pos is not None:
            # Match the truncation logic in tokenize_sequence (max_seq_len - 2 for SOS/EOS)
            seq_len = min(len(sample['dna_seq']), self.max_seq_len - 2)
            
            # Pad or truncate to match sequence length (excluding SOS/EOS)
            if dna_pos.size(0) > seq_len:
                dna_pos = dna_pos[:seq_len]
            elif dna_pos.size(0) < seq_len:
                # Pad with last coordinate (simple approach)
                padding = dna_pos[-1:].repeat(seq_len - dna_pos.size(0), 1)
                dna_pos = torch.cat([dna_pos, padding], dim=0)
            
            # Create full position tensor: [SOS] + coords + [EOS] + [PAD...]
            full_dna_pos = torch.zeros(self.max_seq_len, 3, dtype=torch.float)
            full_dna_pos[1:1+seq_len] = dna_pos[:seq_len]  # Place after SOS token
            dna_pos = full_dna_pos
        else:
            # No structure available - use zeros (will be masked in loss)
            dna_pos = torch.zeros(self.max_seq_len, 3, dtype=torch.float)
            has_dna_structure = False
        
        return {
            'x': x,
            'pos': pos,
            'edge_index': edge_index,
            'edge_attr': edge_attr,
            'dna_tokens': dna_tokens,
            'dna_padding_mask': padding_mask,
            'dna_pos': dna_pos,  # [max_seq_len, 3] - DNA 3D coordinates
            'has_dna_structure': torch.tensor(1.0 if has_dna_structure else 0.0, dtype=torch.float),
            'pdb_id': sample['pdb_id'],
            'chain_id': sample['chain_id']
        }


def collate_fn(batch):
    """
    Collate function for batching graph data.
    
    Uses PyG's Batch to combine multiple graphs.
    """
    from torch_geometric.data import Data, Batch
    
    # Separate graph data and sequences
    graph_list = []
    dna_tokens_list = []
    dna_mask_list = []
    pdb_ids = []
    chain_ids = []
    
    dna_pos_list = []
    has_structure_list = []
    
    for item in batch:
        # Create PyG Data object
        data = Data(
            x=item['x'],
            pos=item['pos'],
            edge_index=item['edge_index'],
            edge_attr=item['edge_attr']
        )
        graph_list.append(data)
        
        dna_tokens_list.append(item['dna_tokens'])
        dna_mask_list.append(item['dna_padding_mask'])
        dna_pos_list.append(item['dna_pos'])
        has_structure_list.append(item['has_dna_structure'])
        pdb_ids.append(item['pdb_id'])
        chain_ids.append(item['chain_id'])
    
    # Batch graphs
    batched_graph = Batch.from_data_list(graph_list)
    
    # Stack sequences and structures
    dna_tokens = torch.stack(dna_tokens_list)
    dna_padding_mask = torch.stack(dna_mask_list)
    dna_pos = torch.stack(dna_pos_list)  # [B, max_seq_len, 3]
    has_dna_structure = torch.stack(has_structure_list)  # [B]
    
    return {
        'x': batched_graph.x,
        'edge_index': batched_graph.edge_index,
        'edge_attr': batched_graph.edge_attr,
        'batch': batched_graph.batch,
        'pos': batched_graph.pos,
        'dna_tokens': dna_tokens,
        'dna_padding_mask': dna_padding_mask,
        'dna_pos': dna_pos,  # DNA 3D coordinates
        'has_dna_structure': has_dna_structure,  # Binary mask for samples with structure
        'pdb_ids': pdb_ids,
        'chain_ids': chain_ids
    }


def create_dataloader(graph_dir, dna_csv, batch_size=8, max_seq_len=100, 
                     shuffle=True, num_workers=4):
    """Create DataLoader for pretraining."""
    from torch.utils.data import DataLoader
    
    dataset = PretrainDataset(graph_dir, dna_csv, max_seq_len)
    
    dataloader = DataLoader(
        dataset,
        batch_size=batch_size,
        shuffle=shuffle,
        num_workers=num_workers,
        collate_fn=collate_fn,
        pin_memory=True
    )
    
    return dataloader
