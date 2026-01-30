"""
config.py - Configuration for AptaGen-3D Model

Optimized for:
- GPU: RTX 5080 16GB VRAM
- RAM: 16GB
- CPU: Intel Ultra 9

Features:
- Early Fusion architecture (Physical + ESM-2)
- Increased model complexity for 16GB VRAM
- Advanced training techniques
"""

import os
from dataclasses import dataclass, field
from typing import List, Dict, Optional

# Nucleic Acid Vocabulary
NUCLEIC_ACID_VOCAB = {
    '<pad>': 0, '<sos>': 1, '<eos>': 2, '<unk>': 3,
    'A': 4, 'C': 5, 'G': 6, 'T': 7, 'U': 8, 'N': 9
}

ID_TO_NUCLEIC = {v: k for k, v in NUCLEIC_ACID_VOCAB.items()}


@dataclass
class ModelConfig:
    """
    Model configuration optimized for RTX 5080 16GB.
    
    Model size: ~50M parameters
    Estimated VRAM: ~8-10GB (with batch size 16)
    """
    
    # ============ Feature Dimensions ============
    physical_dim: int = 31       # Electrostatics, SASA, H-bond, Pocket, etc.
    esm2_dim: int = 640          # ESM-2 150M embeddings
    atom_feature_dim: int = 671  # physical + esm2 = 31 + 640
    
    # ============ GNN Encoder (Increased for 16GB) ============
    hidden_dim: int = 384        # Increased from 256
    gnn_layers: int = 6          # Increased from 4
    gnn_heads: int = 8           # Increased from 4
    edge_dim: int = 32           # Edge features (distance bins, bond types)
    
    # ============ Decoder (Increased) ============
    vocab_size: int = len(NUCLEIC_ACID_VOCAB)
    max_seq_len: int = 150       # Increased from 100
    decoder_layers: int = 6      # Increased from 4
    nhead: int = 8
    dim_feedforward: int = 1536  # Increased from 1024
    
    # ============ Regularization ============
    dropout: float = 0.15         # Slightly higher for regularization
    attention_dropout: float = 0.1
    path_dropout: float = 0.1     # Stochastic depth
    label_smoothing: float = 0.1  # Soft targets
    
    # ============ Architecture Enhancements ============
    use_rotary_embedding: bool = True   # RoPE for position encoding
    use_gated_attention: bool = True    # Gated attention mechanism
    use_layer_scale: bool = True        # Layer scale initialization
    layer_scale_init: float = 1e-4
    
    # ============ Training (Base Defaults) ============
    gradient_checkpointing: bool = True  # Trade compute for memory
    use_amp: bool = True                 # Mixed precision
    use_ema: bool = True                 # Exponential moving average
    max_grad_norm: float = 1.0           # Gradient clipping


@dataclass
class PretrainConfig(ModelConfig):
    """
    Pretraining configuration with advanced training techniques.
    
    Optimized for learning protein-DNA binding patterns.
    """
    
    # ============ Optimizer (NaN-safe settings) ============
    optimizer: str = 'AdamW'
    lr: float = 1e-4              # Reduced from 3e-4 for stability
    min_lr: float = 1e-6          # Minimum LR for cosine annealing
    weight_decay: float = 0.01    # Reduced from 0.05 for stability
    beta1: float = 0.9
    beta2: float = 0.999          # Standard value for stability
    eps: float = 1e-6             # Increased from 1e-8 to prevent division issues in AMP
    
    # ============ Learning Rate Schedule ============
    scheduler: str = 'cosine_warmup'  # Options: cosine_warmup, one_cycle, reduce_on_plateau
    warmup_epochs: int = 5
    warmup_ratio: float = 0.05    # Reduced from 0.1 for gentler warmup
    
    # ============ Training (NaN-safe settings) ============
    batch_size: int = 1           # Reduced to 1 to fix OOM (large proteins)
    epochs: int = 100             # More epochs for thorough learning
    gradient_accumulation: int = 32 # Effective batch size = 32
    max_grad_norm: float = 0.5    # Reduced from 1.0 for tighter gradient control
    
    # ============ Data Augmentation ============
    use_augmentation: bool = True
    coord_noise_std: float = 0.1  # Add noise to atom coordinates
    edge_dropout: float = 0.1     # Randomly drop edges
    feature_mask_prob: float = 0.15  # Mask some features (like BERT)
    sequence_mask_prob: float = 0.10  # Mask DNA tokens for denoising
    
    # ============ Regularization Techniques ============
    use_ema: bool = True          # Exponential Moving Average
    ema_decay: float = 0.9999
    use_mixup: bool = True        # MixUp augmentation
    mixup_alpha: float = 0.2
    
    # ============ Advanced Training ============
    use_amp: bool = True          # Mixed precision
    compile_model: bool = False   # torch.compile for speed (False for Windows compatibility)
    gradient_checkpointing: bool = True  # Trade compute for memory (Enable for OOM)
    
    # ============ Curriculum Learning ============
    curriculum_enabled: bool = True       # Start with simple proteins
    curriculum_phases: int = 3            # Number of difficulty phases
    curriculum_warmup_epochs: int = 10    # Epochs before increasing difficulty
    min_seq_len: int = 5                  # Minimum DNA sequence length
    max_seq_len_phase1: int = 50          # Phase 1: short sequences (increased from 30)
    max_seq_len_phase2: int = 100         # Phase 2: medium sequences (increased from 60)
    max_seq_len_phase3: int = 150         # Phase 3: all sequences (max_seq_len)
    max_atoms_phase1: int = 5000          # Phase 1: small proteins (increased from 3000)
    max_atoms_phase2: int = 8000          # Phase 2: medium proteins
    max_atoms_phase3: int = 12000         # Phase 3: larger proteins
    
    # ============ Early Stopping ============
    early_stopping_enabled: bool = True   # Enable early stopping
    early_stopping_patience: int = 20     # Epochs without improvement before stopping
    early_stopping_min_delta: float = 0.001  # Minimum improvement to count as progress
    
    # ============ DNA Structure Supervision ============
    use_structure_loss: bool = True          # Enable DNA structure prediction loss
    lambda_seq_loss: float = 1.0             # Weight for sequence loss
    lambda_structure_loss: float = 0.05      # Reduced from 0.5 to prevent gradient explosion
    lambda_coord_loss: float = 0.0          # Weight for coordinate MSE loss (optional, requires alignment)
    use_coord_loss: bool = False            # Whether to use coordinate loss (experimental)
    
    # ============ Evaluation Metrics ============
    compute_sequence_accuracy: bool = True   # Track nucleotide accuracy
    compute_perplexity: bool = True          # Language modeling quality
    compute_sequence_recovery: bool = True   # How often is original recovered
    log_sample_outputs: bool = True          # Log generated samples
    num_samples_to_log: int = 5              # How many samples to log
    
    # ============ Data ============
    graph_dir: str = 'data/pretrain/final_graphs'
    dna_csv: str = 'data/pretrain/dna_sequences.csv'
    val_split: float = 0.1        # 10% for validation
    max_atoms: int = 12000        # Stricter filter to prevent OOM (reduced from 15000)

    
    # ============ Logging & Saving ============
    output_dir: str = 'checkpoints/pretrain'
    log_every: int = 50
    eval_every: int = 1           # Evaluate every N epochs
    save_every: int = 5
    save_top_k: int = 3           # Keep top K checkpoints
    
    # ============ Hardware ============
    num_workers: int = 4          # Reduced for Windows stability
    pin_memory: bool = True
    prefetch_factor: int = 2      # Reduced for memory stability


@dataclass
class FinetuneConfig(ModelConfig):
    """Fine-tuning configuration for aptamer-specific data."""
    
    # ============ Lower LR for fine-tuning ============
    lr: float = 5e-5
    min_lr: float = 1e-7
    weight_decay: float = 0.01    # Less regularization
    
    # ============ Training ============
    batch_size: int = 8
    epochs: int = 200
    gradient_accumulation: int = 4
    
    # ============ Scheduler ============
    scheduler: str = 'cosine_warmup'
    warmup_epochs: int = 10
    
    # ============ Less augmentation for fine-tuning ============
    use_augmentation: bool = True
    coord_noise_std: float = 0.05
    edge_dropout: float = 0.05
    
    # ============ Paths ============
    data_root: str = 'data/finetune'
    csv_file: str = 'data/finetune/aptamer_data.csv'
    output_dir: str = 'checkpoints/finetune'
    pretrained_ckpt: str = 'checkpoints/pretrain/best_model.pt'
    
    # ============ Advanced ============
    use_amp: bool = True
    freeze_encoder_epochs: int = 5  # Freeze encoder for first N epochs


def get_config(config_type='model'):
    """Get configuration by type."""
    if config_type == 'pretrain':
        return PretrainConfig()
    elif config_type == 'finetune':
        return FinetuneConfig()
    else:
        return ModelConfig()


def estimate_model_size(config: ModelConfig) -> dict:
    """Estimate model size and memory usage."""
    # Rough parameter count estimation
    gnn_params = config.atom_feature_dim * config.hidden_dim  # Input proj
    gnn_params += config.gnn_layers * config.hidden_dim * config.hidden_dim * 4  # Conv layers
    
    decoder_params = config.vocab_size * config.hidden_dim  # Embedding
    decoder_params += config.decoder_layers * config.hidden_dim * config.hidden_dim * 12  # Attention + FFN
    decoder_params += config.hidden_dim * config.vocab_size  # Output proj
    
    total_params = gnn_params + decoder_params
    
    # Memory estimation (4 bytes per param + gradients + optimizer states)
    param_memory_gb = total_params * 4 / (1024**3)
    training_memory_gb = param_memory_gb * 8  # Rough estimate with gradients + optimizer
    
    return {
        'total_params': total_params,
        'param_memory_gb': param_memory_gb,
        'estimated_training_gb': training_memory_gb
    }
