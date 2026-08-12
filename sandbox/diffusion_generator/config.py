from __future__ import annotations

from dataclasses import dataclass


@dataclass
class DiffusionDataConfig:
    metadata_path: str = "data/finetune/finetune_feature_dataset_per_site/metadata.parquet"
    min_seq_len: int = 15
    max_seq_len: int = 80
    max_rows: int = 128
    site_max_nodes: int = 128
    seed: int = 42


@dataclass
class DiffusionModelConfig:
    pad_token_id: int = 0
    a_token_id: int = 1
    c_token_id: int = 2
    g_token_id: int = 3
    t_token_id: int = 4
    n_token_id: int = 5
    mask_token_id: int = 6
    vocab_size: int = 7

    lock_dim: int = 33
    esm_dim: int = 64
    site_dim: int = 256
    hidden_dim: int = 256
    num_layers: int = 4
    num_heads: int = 8
    dim_feedforward: int = 768
    dropout: float = 0.1
    max_seq_len: int = 120
    num_diffusion_steps: int = 32
    min_mask_prob: float = 0.05
    max_mask_prob: float = 0.85
    random_replace_prob: float = 0.15
    use_length_conditioning: bool = True
    length_token_bins: int = 14


@dataclass
class DiffusionTrainingConfig:
    batch_size: int = 4
    lr: float = 3e-4
    weight_decay: float = 0.01
    steps: int = 5
    grad_clip: float = 1.0
    device: str = "cpu"
    seed: int = 42
    sample_after_train: bool = True

