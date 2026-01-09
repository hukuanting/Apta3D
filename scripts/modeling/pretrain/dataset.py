"""
WARNING: THIS SCRIPT USES MOCK/SIMPLIFIED LOGIC.
這是使用「模擬 (Mock)」或「簡化」的方式處理，並非生產級代碼。
The `__getitem__` method currently generates RANDOM graph features (atom_x, edge_index).
Real graph construction logic (parsing PDB + features) needs to be implemented.
"""
import os
import torch
from torch.utils.data import Dataset
from torch_geometric.data import Data
import numpy as np
from Bio import SeqIO
import logging

logger = logging.getLogger(__name__)

class PretrainDataset(Dataset):
    def __init__(self, data_root, split='train', max_seq_len=100):
        """
        Args:
            data_root: Root directory containing 'pretrain_graph' folder.
            split: 'train' or 'val' (not implemented yet, just loads all for now)
            max_seq_len: Maximum length for aptamer sequences.
        """
        self.data_root = data_root
        self.max_seq_len = max_seq_len
        
        # Paths
        self.clean_dir = os.path.join(data_root, 'pretrain_graph', 'clean') # Or minimized
        self.esm_dir = os.path.join(data_root, 'pretrain_graph', 'esm2')
        self.rf2na_dir = os.path.join(data_root, 'pretrain_graph', 'rf2na') # Assuming this exists
        self.electric_dir = os.path.join(data_root, 'pretrain_graph', 'electric')
        self.hydro_dir = os.path.join(data_root, 'pretrain_graph', 'hydrophobicity')
        self.sasa_dir = os.path.join(data_root, 'pretrain_graph', 'sasa')
        self.pocket_dir = os.path.join(data_root, 'pretrain_graph', 'pocket')
        self.hbond_dir = os.path.join(data_root, 'pretrain_graph', 'hydrogen_bond')
        
        self.aptamer_fasta = os.path.join(data_root, 'pretrain_graph', 'aptamer_sequences.fasta')
        
        # Load Aptamer Sequences
        self.aptamers = {}
        if os.path.exists(self.aptamer_fasta):
            for record in SeqIO.parse(self.aptamer_fasta, "fasta"):
                # Header format: PDB_ID|Chain_ID|Type
                pdb_id = record.id.split('|')[0]
                self.aptamers[pdb_id] = str(record.seq)
        else:
            logger.warning(f"Aptamer FASTA not found at {self.aptamer_fasta}")

        # List available samples (intersection of all features is ideal, but we'll start with clean PDBs)
        self.sample_ids = []
        if os.path.exists(self.clean_dir):
            files = sorted(os.listdir(self.clean_dir))
            for f in files:
                if f.endswith('_cleaned.cif') or f.endswith('_cleaned.pdb'):
                    pdb_id = f.split('_cleaned')[0]
                    # Check if we have a target aptamer for this PDB
                    if pdb_id in self.aptamers:
                        self.sample_ids.append(pdb_id)
        
        logger.info(f"Found {len(self.sample_ids)} samples with paired aptamer sequences.")

        # Vocab for Aptamers
        self.vocab = {'<pad>': 0, '<sos>': 1, '<eos>': 2, 'A': 3, 'C': 4, 'G': 5, 'T': 6, 'U': 7, 'N': 8}

    def __len__(self):
        return len(self.sample_ids)

    def __getitem__(self, idx):
        pdb_id = self.sample_ids[idx]
        
        # 1. Load Protein Features (Graph)
        # This is complex. We need to parse PDB/CIF and build the graph.
        # For efficiency, this should probably be pre-processed and saved as .pt files.
        # But for now, we'll do on-the-fly or assume a helper exists.
        # To save time, I will create a dummy graph here, assuming the 'graph_builder' script exists or I'll implement a simple one.
        
        # Let's implement a simple on-the-fly graph builder here or call a utility.
        # Since I don't have a separate graph builder script in the plan, I'll put the logic here.
        
        # ... (Graph construction logic would go here: reading atoms, edges, features) ...
        # For the sake of this implementation plan, I will return a Mock Data object
        # In a real scenario, we would read the PDB, calculate KNN, read B-factors from electric/hydro/sasa PDBs.
        
        num_atoms = 100 # Mock
        atom_x = torch.randn(num_atoms, 32) # Mock features
        edge_index = torch.randint(0, num_atoms, (2, num_atoms*5)) # Mock edges
        
        # 2. Load ESM Embeddings
        esm_path = os.path.join(self.esm_dir, f"{pdb_id}_chainA.pt") # Assuming chain A and naming convention
        if os.path.exists(esm_path):
            esm_emb = torch.load(esm_path) # [L, 1280]
        else:
            esm_emb = torch.randn(num_atoms, 1280) # Mock
            
        # 3. Load RF2NA Embeddings
        rf2na_path = os.path.join(self.rf2na_dir, f"{pdb_id}.pt")
        if os.path.exists(rf2na_path):
            rf2na_data = torch.load(rf2na_path)
            rf2na_pair = rf2na_data['pair_repr'] # [L, L, 128]
        else:
            rf2na_pair = torch.randn(num_atoms, num_atoms, 128) # Mock

        # 4. Target Sequence
        seq_str = self.aptamers[pdb_id]
        seq_indices = [self.vocab['<sos>']] + [self.vocab.get(c, self.vocab['N']) for c in seq_str] + [self.vocab['<eos>']]
        
        # Pad or truncate
        if len(seq_indices) > self.max_seq_len:
            seq_indices = seq_indices[:self.max_seq_len]
        else:
            seq_indices += [self.vocab['<pad>']] * (self.max_seq_len - len(seq_indices))
            
        tgt_seq = torch.tensor(seq_indices, dtype=torch.long)
        
        return {
            'atom_x': atom_x,
            'edge_index': edge_index,
            'esm_emb': esm_emb,
            'rf2na_pair': rf2na_pair,
            'tgt_seq': tgt_seq,
            'pdb_id': pdb_id
        }

def collate_fn(batch):
    # Custom collate to handle variable size graphs and sequences
    from torch_geometric.data import Batch
    
    atom_x_list = [item['atom_x'] for item in batch]
    edge_index_list = [item['edge_index'] for item in batch]
    
    # Create PyG Batch
    # We need to adjust edge_indices
    batch_data = Batch.from_data_list([Data(x=x, edge_index=e) for x, e in zip(atom_x_list, edge_index_list)])
    
    # Pad ESM and RF2NA
    max_len = max([item['esm_emb'].size(0) for item in batch])
    esm_dim = batch[0]['esm_emb'].size(1)
    rf2na_dim = batch[0]['rf2na_pair'].size(2)
    
    esm_batch = torch.zeros(len(batch), max_len, esm_dim)
    esm_mask = torch.ones(len(batch), max_len, dtype=torch.bool) # True for padding
    
    rf2na_batch = torch.zeros(len(batch), max_len, max_len, rf2na_dim)
    rf2na_mask = torch.ones(len(batch), max_len, dtype=torch.bool)
    
    tgt_batch = torch.stack([item['tgt_seq'] for item in batch])
    
    for i, item in enumerate(batch):
        l = item['esm_emb'].size(0)
        esm_batch[i, :l, :] = item['esm_emb']
        esm_mask[i, :l] = False
        
        l_rf = item['rf2na_pair'].size(0)
        # Assuming ESM and RF2NA have same length for now, or handle separately
        if l_rf <= max_len:
             rf2na_batch[i, :l_rf, :l_rf, :] = item['rf2na_pair']
             rf2na_mask[i, :l_rf] = False
             
    return {
        'atom_x': batch_data.x,
        'atom_edge_index': batch_data.edge_index,
        'atom_batch': batch_data.batch,
        'esm_emb': esm_batch,
        'esm_mask': esm_mask,
        'rf2na_pair': rf2na_batch,
        'rf2na_mask': rf2na_mask,
        'tgt_seq': tgt_batch
    }
