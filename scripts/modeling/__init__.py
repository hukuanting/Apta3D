"""
AptaGen-3D Modeling Module

Contains:
- config.py: Model and training configurations
- core_models.py: AptaGen3D model architecture (Dual-Encoder + Decoder)
- dataset.py: Data loading for pretraining
"""

from .config import ModelConfig, PretrainConfig, FinetuneConfig, get_config
from .config import NUCLEIC_ACID_VOCAB, ID_TO_NUCLEIC
from .core_models import AptaGen3D, ProteinEncoder, SequenceDecoder, build_model
from .dataset import PretrainDataset, create_dataloader, collate_fn

__all__ = [
    # Config
    'ModelConfig',
    'PretrainConfig', 
    'FinetuneConfig',
    'get_config',
    'NUCLEIC_ACID_VOCAB',
    'ID_TO_NUCLEIC',
    
    # Models
    'AptaGen3D',
    'ProteinEncoder',
    'SequenceDecoder',
    'build_model',
    
    # Dataset
    'PretrainDataset',
    'create_dataloader',
    'collate_fn',
]