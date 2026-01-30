"""
pretrain.py - Enhanced Pretraining Script for AptaGen-3D

Advanced Training Features:
- Data Augmentation (coordinate noise, edge dropout, feature masking)
- Learning Rate Scheduling (cosine warmup, one-cycle)
- Exponential Moving Average (EMA)
- MixUp augmentation
- Gradient accumulation and clipping
- Mixed precision training (AMP)
- Validation and early stopping
- Comprehensive logging

Optimized for RTX 5080 16GB.
"""

import os
import sys
import argparse
import logging
import json
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.optim import AdamW
from torch.amp import autocast, GradScaler  # Updated API (avoids deprecation warning)
from pathlib import Path
from tqdm import tqdm
from datetime import datetime
from copy import deepcopy
import random
import numpy as np

# Add parent directory to path
sys.path.insert(0, str(Path(__file__).parent.parent.parent.parent))

from scripts.modeling.config import PretrainConfig, NUCLEIC_ACID_VOCAB
from scripts.modeling.core_models import AptaGen3D, count_parameters
from scripts.modeling.dataset import create_dataloader
from scripts.modeling.pretrain_structural_losses import DNAStructureLoss

# Setup logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)


import gc

# Optimize CUDA memory allocation to prevent fragmentation
# Note: Using PYTORCH_ALLOC_CONF as PYTORCH_CUDA_ALLOC_CONF is deprecated in newer versions
os.environ['PYTORCH_ALLOC_CONF'] = 'max_split_size_mb:128'

def set_seed(seed: int = 42):
    """Set random seeds for reproducibility."""
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False


# ============ Learning Rate Schedulers ============

class CosineWarmupScheduler:
    """Cosine annealing with linear warmup."""
    def __init__(self, optimizer, warmup_steps, total_steps, min_lr=1e-6):
        self.optimizer = optimizer
        self.warmup_steps = warmup_steps
        self.total_steps = total_steps
        self.min_lr = min_lr
        self.base_lrs = [group['lr'] for group in optimizer.param_groups]
        self.current_step = 0

    def step(self):
        self.current_step += 1
        if self.current_step < self.warmup_steps:
            # Linear warmup
            lr_mult = self.current_step / self.warmup_steps
        else:
            # Cosine annealing
            progress = (self.current_step - self.warmup_steps) / (self.total_steps - self.warmup_steps)
            lr_mult = 0.5 * (1 + np.cos(np.pi * progress))
        
        for group, base_lr in zip(self.optimizer.param_groups, self.base_lrs):
            group['lr'] = max(self.min_lr, base_lr * lr_mult)
    
    def get_lr(self):
        return [group['lr'] for group in self.optimizer.param_groups]


class OneCycleScheduler:
    """One-cycle learning rate policy."""
    def __init__(self, optimizer, max_lr, total_steps, pct_start=0.3, div_factor=25, final_div_factor=1e4):
        self.optimizer = optimizer
        self.max_lr = max_lr
        self.total_steps = total_steps
        self.pct_start = pct_start
        self.div_factor = div_factor
        self.final_div_factor = final_div_factor
        self.current_step = 0
        
        self.initial_lr = max_lr / div_factor
        self.min_lr = max_lr / final_div_factor

    def step(self):
        self.current_step += 1
        pct = self.current_step / self.total_steps
        
        if pct < self.pct_start:
            # Warmup phase
            lr = self.initial_lr + (self.max_lr - self.initial_lr) * (pct / self.pct_start)
        else:
            # Annealing phase
            pct_remaining = (pct - self.pct_start) / (1 - self.pct_start)
            lr = self.max_lr - (self.max_lr - self.min_lr) * pct_remaining
        
        for group in self.optimizer.param_groups:
            group['lr'] = lr
    
    def get_lr(self):
        return [group['lr'] for group in self.optimizer.param_groups]


# ============ Exponential Moving Average ============

class EMA:
    """Exponential Moving Average for model parameters."""
    def __init__(self, model, decay=0.9999):
        self.model = model
        self.decay = decay
        self.shadow = {}
        self.backup = {}
        
        for name, param in model.named_parameters():
            if param.requires_grad:
                self.shadow[name] = param.data.clone()

    def update(self):
        for name, param in self.model.named_parameters():
            if param.requires_grad:
                self.shadow[name] = self.decay * self.shadow[name] + (1 - self.decay) * param.data

    def apply_shadow(self):
        """Apply EMA weights for evaluation."""
        for name, param in self.model.named_parameters():
            if param.requires_grad:
                self.backup[name] = param.data.clone()
                param.data = self.shadow[name]

    def restore(self):
        """Restore original weights after evaluation."""
        for name, param in self.model.named_parameters():
            if param.requires_grad:
                param.data = self.backup[name]
        self.backup = {}


# ============ Data Augmentation ============

class DataAugmentor:
    """Data augmentation for protein-DNA data."""
    def __init__(self, config: PretrainConfig):
        self.coord_noise_std = config.coord_noise_std
        self.edge_dropout = config.edge_dropout
        self.feature_mask_prob = config.feature_mask_prob
        self.sequence_mask_prob = config.sequence_mask_prob
        self.use_mixup = config.use_mixup
        self.mixup_alpha = config.mixup_alpha
        self.enabled = config.use_augmentation

    def augment_coordinates(self, pos):
        """Add Gaussian noise to atom coordinates."""
        if self.coord_noise_std > 0:
            noise = torch.randn_like(pos) * self.coord_noise_std
            return pos + noise
        return pos

    def augment_edges(self, edge_index, num_nodes):
        """Randomly drop edges."""
        if self.edge_dropout > 0:
            num_edges = edge_index.size(1)
            keep_mask = torch.rand(num_edges, device=edge_index.device) > self.edge_dropout
            return edge_index[:, keep_mask]
        return edge_index

    def augment_features(self, x):
        """Randomly mask features (BERT-style)."""
        if self.feature_mask_prob > 0:
            mask = torch.rand_like(x) < self.feature_mask_prob
            return x.masked_fill(mask, 0)
        return x

    def augment_sequence(self, tokens, vocab):
        """Randomly mask DNA tokens for denoising."""
        if self.sequence_mask_prob > 0:
            mask = torch.rand_like(tokens.float()) < self.sequence_mask_prob
            # Don't mask special tokens
            mask = mask & (tokens >= vocab['A'])
            return tokens.masked_fill(mask, vocab['<unk>'])
        return tokens

    def mixup(self, x1, x2, y1, y2):
        """MixUp augmentation for regularization."""
        if self.use_mixup:
            lam = np.random.beta(self.mixup_alpha, self.mixup_alpha)
            x_mixed = lam * x1 + (1 - lam) * x2
            return x_mixed, lam
        return x1, 1.0

    def __call__(self, batch, training=True):
        if not self.enabled or not training:
            return batch
        
        # Augment coordinates
        if 'pos' in batch:
            batch['pos'] = self.augment_coordinates(batch['pos'])
        
        # Augment edges
        if 'edge_index' in batch:
            num_nodes = batch['x'].size(0)
            batch['edge_index'] = self.augment_edges(batch['edge_index'], num_nodes)
        
        # Augment features
        batch['x'] = self.augment_features(batch['x'])
        
        return batch


# ============ Trainer ============

class Trainer:
    """Enhanced trainer with curriculum learning and comprehensive metrics."""
    
    def __init__(self, config: PretrainConfig):
        self.config = config
        self.device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
        
        # Set seed
        set_seed(42)
        
        # Output directory
        self.output_dir = Path(config.output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        
        # Model
        logger.info("Initializing model...")
        self.model = AptaGen3D(config).to(self.device)
        
        # Compile model for speed (PyTorch 2.0+)
        if config.compile_model and hasattr(torch, 'compile'):
            logger.info("Compiling model with torch.compile...")
            self.model = torch.compile(self.model)
        
        num_params = count_parameters(self.model)
        logger.info(f"Model parameters: {num_params:,}")
        
        # Optimizer
        self.optimizer = AdamW(
            self.model.parameters(),
            lr=config.lr,
            weight_decay=config.weight_decay,
            betas=(config.beta1, config.beta2),
            eps=config.eps
        )
        
        # Multi-task loss: sequence + structure
        self.criterion = DNAStructureLoss(
            lambda_seq=config.lambda_seq_loss,
            lambda_dist=config.lambda_structure_loss,
            lambda_coord=config.lambda_coord_loss,
            ignore_index=NUCLEIC_ACID_VOCAB['<pad>'],
            use_distance_loss=config.use_structure_loss,
            use_coord_loss=config.use_coord_loss
        )
        
        # Legacy single-task loss (for backward compatibility)
        self.seq_criterion = nn.CrossEntropyLoss(
            ignore_index=NUCLEIC_ACID_VOCAB['<pad>'],
            label_smoothing=config.label_smoothing
        )
        
        # Mixed precision (updated API to avoid deprecation warning)
        self.use_amp = config.use_amp and torch.cuda.is_available()
        self.scaler = GradScaler('cuda', enabled=self.use_amp)
        
        # EMA
        self.ema = EMA(self.model, config.ema_decay) if config.use_ema else None
        
        # Data augmentation
        self.augmentor = DataAugmentor(config)
        
        # Tracking
        self.global_step = 0
        self.best_val_loss = float('inf')
        self.train_losses = []
        self.val_losses = []
        self.val_accuracies = []
        self.val_perplexities = []
        
        # Curriculum learning
        self.curriculum_phase = 1
        self.curriculum_phases = [
            {'max_atoms': config.max_atoms_phase1, 'max_seq_len': config.max_seq_len_phase1},
            {'max_atoms': config.max_atoms_phase2, 'max_seq_len': config.max_seq_len_phase2},
            {'max_atoms': config.max_atoms_phase3, 'max_seq_len': config.max_seq_len_phase3},
        ]
        
        # Early stopping
        self.early_stopping_counter = 0
        self.early_stopping_patience = config.early_stopping_patience
        self.early_stopping_min_delta = config.early_stopping_min_delta
    
    def get_curriculum_settings(self, epoch):
        """Get curriculum settings based on current epoch."""
        if not self.config.curriculum_enabled:
            return {'max_atoms': self.config.max_atoms, 'max_seq_len': self.config.max_seq_len}
        
        warmup = self.config.curriculum_warmup_epochs
        if epoch < warmup:
            return self.curriculum_phases[0]
        elif epoch < warmup * 2:
            return self.curriculum_phases[1]
        else:
            return self.curriculum_phases[2]
    
    def compute_metrics(self, logits, targets, padding_mask=None):
        """Compute accuracy and perplexity with NaN protection."""
        # Get predictions
        preds = logits.argmax(dim=-1)
        
        # Mask out padding
        if padding_mask is not None:
            mask = ~padding_mask[:, 1:]  # Shift to match targets
            mask_flat = mask.reshape(-1)
        else:
            mask_flat = torch.ones(targets.reshape(-1).shape, dtype=torch.bool, device=targets.device)
        
        # Accuracy (ignoring padding)
        preds_flat = preds.reshape(-1)
        targets_flat = targets.reshape(-1)
        
        correct = (preds_flat == targets_flat) & mask_flat
        total = mask_flat.sum()
        accuracy = correct.sum().float() / total.float() if total > 0 else torch.tensor(0.0)
        
        # Perplexity with NaN protection
        try:
            logits_flat = logits.reshape(-1, logits.size(-1)).float()  # Ensure float32
            loss = F.cross_entropy(logits_flat, targets_flat, ignore_index=NUCLEIC_ACID_VOCAB['<pad>'], reduction='mean')
            
            # Clamp loss to prevent extreme perplexity values
            loss = torch.clamp(loss, max=20.0)  # exp(20) ≈ 485 million, reasonable max
            
            if torch.isnan(loss) or torch.isinf(loss):
                perplexity = torch.tensor(1000.0)  # Default high perplexity for NaN
            else:
                perplexity = torch.exp(loss)
        except Exception as e:
            logger.warning(f"Error computing perplexity: {e}")
            perplexity = torch.tensor(1000.0)
        
        return {
            'accuracy': accuracy.item(),
            'perplexity': perplexity.item()
        }

    def create_scheduler(self, num_training_steps):
        """Create learning rate scheduler."""
        warmup_steps = int(num_training_steps * self.config.warmup_ratio)
        
        if self.config.scheduler == 'cosine_warmup':
            return CosineWarmupScheduler(
                self.optimizer, warmup_steps, num_training_steps, self.config.min_lr
            )
        elif self.config.scheduler == 'one_cycle':
            return OneCycleScheduler(
                self.optimizer, self.config.lr, num_training_steps
            )
        else:
            return None

    def train_step(self, batch):
        """Single training step with NaN-safe input validation and structure supervision."""
        # Move to device
        x = batch['x'].to(self.device)
        edge_index = batch['edge_index'].to(self.device)
        batch_idx = batch['batch'].to(self.device)
        dna_tokens = batch['dna_tokens'].to(self.device)
        dna_padding_mask = batch['dna_padding_mask'].to(self.device)
        edge_attr = batch['edge_attr'].to(self.device)
        
        # DNA structure data (if available)
        dna_pos = batch.get('dna_pos', None)
        has_dna_structure = batch.get('has_dna_structure', None)
        if dna_pos is not None:
            dna_pos = dna_pos.to(self.device)
        if has_dna_structure is not None:
            has_dna_structure = has_dna_structure.to(self.device)

        # Input validation: Skip batch if input contains NaN/Inf
        if torch.isnan(x).any() or torch.isinf(x).any():
            logger.warning("NaN/Inf detected in input features! Skipping batch.")
            return None
        if torch.isnan(edge_attr).any() or torch.isinf(edge_attr).any():
            logger.warning("NaN/Inf detected in edge attributes! Skipping batch.")
            return None
        
        # Apply augmentation
        augmented = self.augmentor({'x': x, 'edge_index': edge_index, 'pos': batch.get('pos')})
        x = augmented['x']
        edge_index = augmented['edge_index']
        
        # Teacher forcing
        input_tokens = dna_tokens[:, :-1]
        target_tokens = dna_tokens[:, 1:]
        input_mask = dna_padding_mask[:, :-1]
        
        # Forward with structure prediction
        with autocast(device_type='cuda', enabled=self.use_amp):
            logits, pred_pos = self.model(
                x, edge_index, batch_idx, input_tokens, 
                edge_attr=edge_attr, 
                tgt_padding_mask=input_mask,
                return_structure=True
            )
            
            # Check model output for NaN (catch issues before loss)
            if torch.isnan(logits).any() or torch.isinf(logits).any():
                logger.warning("NaN/Inf in model output! Skipping batch.")
                return None
            if torch.isnan(pred_pos).any() or torch.isinf(pred_pos).any():
                logger.warning("NaN/Inf in predicted positions! Skipping batch.")
                return None
            
            # Multi-task loss: sequence + structure
            if dna_pos is not None and has_dna_structure is not None:
                # Align target positions with input tokens (shift by 1 for teacher forcing)
                target_pos = dna_pos[:, 1:]  # [B, L-1, 3] - align with logits
                target_mask = input_mask  # [B, L-1]
                
                loss_dict = self.criterion(
                    logits=logits,
                    target_seq=target_tokens,
                    pred_pos=pred_pos,
                    target_pos=target_pos,
                    has_structure=has_dna_structure,
                    padding_mask=target_mask
                )
                loss = loss_dict['total_loss']
            else:
                # Fallback to sequence-only loss if no structure data
                logits_flat = logits.reshape(-1, logits.size(-1)).float()
                targets_flat = target_tokens.reshape(-1)
                loss = self.seq_criterion(logits_flat, targets_flat)
                loss_dict = {'total_loss': loss, 'seq_loss': loss, 'dist_loss': torch.tensor(0.0), 
                           'coord_loss': torch.tensor(0.0), 'has_structure_samples': 0}
        
        # Check for NaN loss
        if torch.isnan(loss) or torch.isinf(loss):
            logger.warning(f"NaN/Inf loss detected! Skipping batch.")
            return None
        
        return loss, loss_dict

    def train_epoch(self, train_loader, scheduler, epoch):
        """Train for one epoch with improved logging."""
        self.model.train()
        total_loss = 0
        num_batches = 0
        nan_count = 0
        
        self.optimizer.zero_grad()
        
        pbar = tqdm(train_loader, desc=f"Epoch {epoch}")
        
        for batch_idx, batch in enumerate(pbar):
            try:
                # Forward and loss
                result = self.train_step(batch)
                
                # Skip NaN batches
                if result is None:
                    nan_count += 1
                    continue
                
                # Unpack result (loss or (loss, loss_dict))
                if isinstance(result, tuple):
                    loss, loss_dict = result
                else:
                    loss = result
                    loss_dict = {'total_loss': loss, 'seq_loss': loss, 'dist_loss': torch.tensor(0.0), 
                               'coord_loss': torch.tensor(0.0), 'has_structure_samples': 0}
                
                loss = loss / self.config.gradient_accumulation
                
                # Backward
                self.scaler.scale(loss).backward()
                
                # Gradient accumulation
                if (batch_idx + 1) % self.config.gradient_accumulation == 0:
                    # Gradient clipping
                    try:
                        self.scaler.unscale_(self.optimizer)
                    except RuntimeError:
                        pass
                        
                    grad_norm = torch.nn.utils.clip_grad_norm_(self.model.parameters(), self.config.max_grad_norm)
                    
                    # Skip step if gradients exploded
                    if torch.isnan(grad_norm) or torch.isinf(grad_norm):
                        logger.warning(f"Gradient explosion at step {self.global_step}! Skipping update.")
                        self.optimizer.zero_grad()
                        continue
                    
                    # Optimizer step
                    self.scaler.step(self.optimizer)
                    self.scaler.update()
                    self.optimizer.zero_grad()
                    
                    # Scheduler step
                    if scheduler:
                        scheduler.step()
                    
                    # EMA update
                    if self.ema:
                        self.ema.update()
                    
                    self.global_step += 1
                    
                    # Periodic memory cleanup (every 100 steps)
                    if self.global_step % 100 == 0:
                        gc.collect()
                        torch.cuda.empty_cache()
                
                # Track loss
                total_loss += loss.item() * self.config.gradient_accumulation
                num_batches += 1
                
                # Progress bar with loss
                avg_loss = total_loss / num_batches if num_batches > 0 else 0
                lr = self.optimizer.param_groups[0]['lr']
                
                # Add structure loss info if available
                postfix = {'loss': f'{avg_loss:.4f}', 'lr': f'{lr:.2e}', 'nan': nan_count}
                if 'seq_loss' in loss_dict:
                    postfix['seq'] = f'{loss_dict["seq_loss"].item():.4f}'
                if 'dist_loss' in loss_dict and loss_dict['dist_loss'].item() > 0:
                    postfix['dist'] = f'{loss_dict["dist_loss"].item():.4f}'
                if 'has_structure_samples' in loss_dict:
                    postfix['struct'] = loss_dict['has_structure_samples']
                
                pbar.set_postfix(postfix)
                
                # Periodic logging (every log_every batches)
                if (batch_idx + 1) % self.config.log_every == 0:
                    logger.info(f"  Step {self.global_step}: loss={avg_loss:.4f}, lr={lr:.2e}")

            except (torch.cuda.OutOfMemoryError, RuntimeError, Exception) as e:
                # Catch OOM, CUDA errors, and AcceleratorErrors
                if "out of memory" in str(e) or "CUDA error" in str(e) or isinstance(e, torch.cuda.OutOfMemoryError):
                    logger.warning(f"OOM/CUDA Error detected at step {self.global_step}: {e}")
                    logger.warning("Attempting to recover...")
                    try:
                        gc.collect()
                        torch.cuda.empty_cache()
                    except Exception as cleanup_error:
                        logger.error(f"Failed to clear cache: {cleanup_error}")
                    
                    self.optimizer.zero_grad()
                    loss = None
                else:
                    raise e
        
        if num_batches == 0:
            logger.error("No valid batches in epoch! Check data or model.")
            return float('nan')
        
        return total_loss / num_batches

    @torch.no_grad()
    def validate(self, val_loader):
        """Validate model and compute comprehensive metrics."""
        self.model.eval()
        
        # Use EMA weights if available
        if self.ema:
            self.ema.apply_shadow()
        
        total_loss = 0
        total_accuracy = 0
        total_perplexity = 0
        num_batches = 0
        nan_batches = 0
        
        for batch in tqdm(val_loader, desc="Validation"):
            x = batch['x'].to(self.device)
            edge_index = batch['edge_index'].to(self.device)
            batch_idx = batch['batch'].to(self.device)
            dna_tokens = batch['dna_tokens'].to(self.device)
            dna_padding_mask = batch['dna_padding_mask'].to(self.device)
            edge_attr = batch['edge_attr'].to(self.device)

            
            input_tokens = dna_tokens[:, :-1]
            target_tokens = dna_tokens[:, 1:]
            input_mask = dna_padding_mask[:, :-1]
            
            # DNA structure data (if available)
            dna_pos = batch.get('dna_pos', None)
            has_dna_structure = batch.get('has_dna_structure', None)
            if dna_pos is not None:
                dna_pos = dna_pos.to(self.device)
            if has_dna_structure is not None:
                has_dna_structure = has_dna_structure.to(self.device)
            
            # Use autocast for consistent precision with training
            with autocast(device_type='cuda', enabled=self.use_amp):
                logits, pred_pos = self.model(
                    x, edge_index, batch_idx, input_tokens, 
                    edge_attr=edge_attr, 
                    tgt_padding_mask=input_mask,
                    return_structure=True
                )
                
                # Multi-task loss
                if dna_pos is not None and has_dna_structure is not None and has_dna_structure.any():
                    target_pos = dna_pos[:, 1:]
                    target_mask = input_mask
                    
                    loss_dict = self.criterion(
                        logits=logits,
                        target_seq=target_tokens,
                        pred_pos=pred_pos,
                        target_pos=target_pos,
                        has_structure=has_dna_structure,
                        padding_mask=target_mask
                    )
                    loss = loss_dict['total_loss']
                else:
                    # Fallback to sequence-only
                    logits_flat = logits.reshape(-1, logits.size(-1)).float()
                    targets_flat = target_tokens.reshape(-1)
                    loss = self.seq_criterion(logits_flat, targets_flat)
            
            # Skip NaN losses
            if torch.isnan(loss) or torch.isinf(loss):
                nan_batches += 1
                continue
            
            # Compute metrics
            metrics = self.compute_metrics(logits, target_tokens, dna_padding_mask)
            
            total_loss += loss.item()
            total_accuracy += metrics['accuracy']
            total_perplexity += metrics['perplexity']
            num_batches += 1
        
        # Restore original weights
        if self.ema:
            self.ema.restore()
        
        # Clean up GPU memory after validation
        gc.collect()
        torch.cuda.empty_cache()
        
        # Handle edge case of all NaN batches
        if num_batches == 0:
            logger.warning(f"All {nan_batches} validation batches produced NaN!")
            return {
                'loss': float('inf'),
                'accuracy': 0.0,
                'perplexity': float('inf')
            }
        
        if nan_batches > 0:
            logger.info(f"Skipped {nan_batches} NaN batches during validation")
        
        return {
            'loss': total_loss / num_batches,
            'accuracy': total_accuracy / num_batches,
            'perplexity': total_perplexity / num_batches
        }

    def save_checkpoint(self, epoch, train_loss, val_loss=None, is_best=False):
        """Save checkpoint with all training state for resumption."""
        checkpoint = {
            'epoch': epoch,
            'global_step': self.global_step,
            'model_state_dict': self.model.state_dict(),
            'optimizer_state_dict': self.optimizer.state_dict(),
            'scaler_state_dict': self.scaler.state_dict(),
            'train_loss': train_loss,
            'val_loss': val_loss,
            'best_val_loss': self.best_val_loss,
            'train_losses': self.train_losses,
            'val_losses': self.val_losses,
            'val_accuracies': self.val_accuracies,
            'val_perplexities': self.val_perplexities,
            'early_stopping_counter': self.early_stopping_counter,
            'config': self.config,
        }
        
        if self.ema:
            checkpoint['ema_shadow'] = self.ema.shadow
        
        # Latest
        torch.save(checkpoint, self.output_dir / 'latest_model.pt')
        
        # Periodic
        if (epoch + 1) % self.config.save_every == 0:
            torch.save(checkpoint, self.output_dir / f'model_epoch_{epoch+1}.pt')
        
        # Best
        if is_best:
            torch.save(checkpoint, self.output_dir / 'best_model.pt')
            logger.info(f"✓ Saved best model (val_loss: {val_loss:.4f})")
    
    def load_checkpoint(self, checkpoint_path):
        """Load checkpoint to resume training."""
        logger.info(f"Loading checkpoint from {checkpoint_path}")
        # weights_only=False required for numpy scalars/older checkpoints
        checkpoint = torch.load(checkpoint_path, map_location=self.device, weights_only=False)
        
        self.model.load_state_dict(checkpoint['model_state_dict'])
        self.optimizer.load_state_dict(checkpoint['optimizer_state_dict'])
        
        if 'scaler_state_dict' in checkpoint:
            self.scaler.load_state_dict(checkpoint['scaler_state_dict'])
        
        self.global_step = checkpoint.get('global_step', 0)
        self.best_val_loss = checkpoint.get('best_val_loss', float('inf'))
        self.train_losses = checkpoint.get('train_losses', [])
        self.val_losses = checkpoint.get('val_losses', [])
        self.val_accuracies = checkpoint.get('val_accuracies', [])
        self.val_perplexities = checkpoint.get('val_perplexities', [])
        self.early_stopping_counter = checkpoint.get('early_stopping_counter', 0)
        
        if self.ema and 'ema_shadow' in checkpoint:
            self.ema.shadow = checkpoint['ema_shadow']
        
        start_epoch = checkpoint.get('epoch', -1) + 1
        logger.info(f"Resuming from epoch {start_epoch}, step {self.global_step}")
        logger.info(f"Best val_loss so far: {self.best_val_loss:.4f}")
        
        return start_epoch

    def train(self, start_epoch=0):
        """Main training loop with curriculum learning."""
        logger.info("="*60)
        logger.info("Starting AptaGen-3D Pretraining")
        logger.info("="*60)
        logger.info(f"Device: {self.device}")
        logger.info(f"Curriculum Learning: {self.config.curriculum_enabled}")
        logger.info(f"Start Epoch: {start_epoch + 1}")
        
        # Import dataset with curriculum support
        from scripts.modeling.dataset import PretrainDataset, collate_fn
        
        # Get initial curriculum settings using start_epoch
        curr_settings = self.get_curriculum_settings(start_epoch)
        logger.info(f"\nPhase 1 Settings: max_atoms={curr_settings['max_atoms']}, max_seq_len={curr_settings['max_seq_len']}")
        
        # Create dataset with curriculum filtering
        logger.info("\nLoading dataset...")
        dataset = PretrainDataset(
            self.config.graph_dir,
            self.config.dna_csv,
            max_seq_len=curr_settings['max_seq_len'],
            max_atoms=curr_settings['max_atoms'],
            min_seq_len=self.config.min_seq_len,
            cache_metadata=True
        )
        
        # Log dataset statistics
        stats = dataset.get_statistics()
        logger.info(f"Dataset stats: {stats}")
        
        # Split train/val
        val_size = int(len(dataset) * self.config.val_split)
        train_size = len(dataset) - val_size
        
        # Need to store indices for curriculum updates
        all_indices = list(range(len(dataset)))
        random.shuffle(all_indices)
        train_indices = all_indices[:train_size]
        val_indices = all_indices[train_size:]
        
        # Create subset datasets
        train_dataset = torch.utils.data.Subset(dataset, train_indices)
        val_dataset = torch.utils.data.Subset(dataset, val_indices)
        
        train_loader = torch.utils.data.DataLoader(
            train_dataset, batch_size=self.config.batch_size, shuffle=True,
            num_workers=self.config.num_workers, collate_fn=collate_fn, 
            pin_memory=self.config.pin_memory
        )
        val_loader = torch.utils.data.DataLoader(
            val_dataset, batch_size=self.config.batch_size, shuffle=False,
            num_workers=self.config.num_workers, collate_fn=collate_fn, 
            pin_memory=self.config.pin_memory
        )
        
        logger.info(f"Train samples: {len(train_dataset)}")
        logger.info(f"Val samples: {len(val_dataset)}")
        
        # Scheduler
        num_training_steps = len(train_loader) * self.config.epochs // self.config.gradient_accumulation
        scheduler = self.create_scheduler(num_training_steps)
        
        # Determine initial phase
        current_phase = 1
        if start_epoch >= self.config.curriculum_warmup_epochs * 2:
            current_phase = 3
        elif start_epoch >= self.config.curriculum_warmup_epochs:
            current_phase = 2
            
        logger.info(f"Resuming at Phase {current_phase}")
        
        # Training loop
        for epoch in range(start_epoch, self.config.epochs):
            # Check for curriculum phase transition
            new_settings = self.get_curriculum_settings(epoch)
            new_phase = 1 if epoch < self.config.curriculum_warmup_epochs else (2 if epoch < self.config.curriculum_warmup_epochs * 2 else 3)
            
            if new_phase != current_phase and self.config.curriculum_enabled:
                logger.info(f"\n🎓 Curriculum transition: Phase {current_phase} → Phase {new_phase}")
                logger.info(f"   New settings: max_atoms={new_settings['max_atoms']}, max_seq_len={new_settings['max_seq_len']}")
                
                # Update dataset filters
                dataset.update_curriculum(
                    max_atoms=new_settings['max_atoms'],
                    max_seq_len=new_settings['max_seq_len']
                )
                
                # Recreate dataloaders with new filtered dataset
                train_size = int(len(dataset) * (1 - self.config.val_split))
                val_size = len(dataset) - train_size
                
                if train_size > 0 and val_size > 0:
                    train_dataset, val_dataset = torch.utils.data.random_split(dataset, [train_size, val_size])
                    
                    train_loader = torch.utils.data.DataLoader(
                        train_dataset, batch_size=self.config.batch_size, shuffle=True,
                        num_workers=self.config.num_workers, collate_fn=collate_fn, 
                        pin_memory=self.config.pin_memory
                    )
                    val_loader = torch.utils.data.DataLoader(
                        val_dataset, batch_size=self.config.batch_size, shuffle=False,
                        num_workers=self.config.num_workers, collate_fn=collate_fn, 
                        pin_memory=self.config.pin_memory
                    )
                    
                    logger.info(f"   Updated samples: Train={len(train_dataset)}, Val={len(val_dataset)}")
                
                current_phase = new_phase
            
            logger.info(f"\n{'='*40}")
            logger.info(f"Epoch {epoch + 1}/{self.config.epochs} (Phase {current_phase})")
            logger.info(f"{'='*40}")
            
            # Train
            train_loss = self.train_epoch(train_loader, scheduler, epoch + 1)
            self.train_losses.append(train_loss)
            
            # Memory cleanup after training epoch
            gc.collect()
            torch.cuda.empty_cache()
            
            # Log GPU memory usage
            if torch.cuda.is_available():
                allocated = torch.cuda.memory_allocated() / 1024**3
                reserved = torch.cuda.memory_reserved() / 1024**3
                logger.info(f"GPU Memory: {allocated:.2f}GB allocated, {reserved:.2f}GB reserved")
            
            # Validate
            if (epoch + 1) % self.config.eval_every == 0:
                val_metrics = self.validate(val_loader)
                val_loss = val_metrics['loss']
                val_acc = val_metrics['accuracy']
                val_ppl = val_metrics['perplexity']
                
                self.val_losses.append(val_loss)
                self.val_accuracies.append(val_acc)
                self.val_perplexities.append(val_ppl)
                
                logger.info(f"Epoch {epoch+1} - Train: {train_loss:.4f}, Val: {val_loss:.4f}, Acc: {val_acc:.2%}, PPL: {val_ppl:.2f}")
                
                # Save best and check early stopping
                is_best = val_loss < (self.best_val_loss - self.early_stopping_min_delta)
                if is_best:
                    self.best_val_loss = val_loss
                    self.early_stopping_counter = 0
                else:
                    self.early_stopping_counter += 1
                    logger.info(f"No improvement for {self.early_stopping_counter} epochs (patience: {self.early_stopping_patience})")
                
                self.save_checkpoint(epoch, train_loss, val_loss, is_best)
                
                # Early stopping check
                if self.config.early_stopping_enabled and self.early_stopping_counter >= self.early_stopping_patience:
                    logger.info(f"\n🛑 Early stopping triggered after {self.early_stopping_patience} epochs without improvement!")
                    break
            else:
                logger.info(f"Epoch {epoch+1} - Train: {train_loss:.4f}")
                self.save_checkpoint(epoch, train_loss)
        
        # Save final
        logger.info("\n" + "="*60)
        logger.info("Pretraining Complete!")
        logger.info(f"Best validation loss: {self.best_val_loss:.4f}")
        logger.info(f"Checkpoints: {self.output_dir}")
        logger.info("="*60)
        
        # Save training history with all metrics
        history = {
            'train_losses': self.train_losses,
            'val_losses': self.val_losses,
            'val_accuracies': self.val_accuracies,
            'val_perplexities': self.val_perplexities,
            'best_val_loss': self.best_val_loss
        }
        with open(self.output_dir / 'training_history.json', 'w') as f:
            json.dump(history, f, indent=2)


def main():
    parser = argparse.ArgumentParser(description='Pretrain AptaGen-3D')
    parser.add_argument('--graph_dir', default='data/pretrain/final_graphs')
    parser.add_argument('--dna_csv', default='data/pretrain/dna_sequences.csv')
    parser.add_argument('--output_dir', default='checkpoints/pretrain')
    parser.add_argument('--batch_size', type=int, default=1)  # Default 1 for memory safety
    parser.add_argument('--epochs', type=int, default=1000)
    parser.add_argument('--lr', type=float, default=3e-4)
    parser.add_argument('--no_amp', action='store_true')
    parser.add_argument('--no_ema', action='store_true')
    parser.add_argument('--no_augment', action='store_true')
    parser.add_argument('--no_curriculum', action='store_true', help='Disable curriculum learning')
    parser.add_argument('--resume', type=str, default=None, help='Path to checkpoint to resume from')
    
    args = parser.parse_args()
    
    config = PretrainConfig()
    config.graph_dir = args.graph_dir
    config.dna_csv = args.dna_csv
    config.output_dir = args.output_dir
    config.batch_size = args.batch_size
    config.epochs = args.epochs
    config.lr = args.lr
    config.use_amp = not args.no_amp
    config.use_ema = not args.no_ema
    config.use_augmentation = not args.no_augment
    config.curriculum_enabled = not args.no_curriculum
    
    trainer = Trainer(config)
    
    # Resume from checkpoint if specified
    start_epoch = 0
    if args.resume:
        start_epoch = trainer.load_checkpoint(args.resume)
    
    trainer.train(start_epoch=start_epoch)


if __name__ == '__main__':
    main()
