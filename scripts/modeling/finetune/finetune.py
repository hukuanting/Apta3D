"""
finetune.py - AptaGen-3D Finetuning Script

Advanced training with:
- Three-phase gradual encoder unfreezing
- Multi-task structural awareness (Distance Matrix Prediction)
- ipTM-gated Kd learning
- Data augmentation (reverse complement, coord noise)
- EMA, Early Stopping, Strong Regularization
"""
import os
import sys
import gc
import torch
import torch.nn as nn
import torch.optim as optim
from torch.utils.data import DataLoader, Subset
from torch.amp import GradScaler, autocast
import argparse
import logging
import json
import random
from collections import defaultdict
from pathlib import Path
from tqdm import tqdm
from copy import deepcopy
import numpy as np

# Add project root to path
sys.path.append(str(Path(__file__).resolve().parents[3]))

from scripts.modeling.core_models import AptaGen3DFinetune, count_parameters
from scripts.modeling.config import FinetuneConfig, ModelConfig, ID_TO_NUCLEIC
from scripts.modeling.finetune.dataset import AptaFinetuneDataset, finetune_collate_fn
from scripts.modeling.structural_losses import StructuralAwareLoss

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.StreamHandler(),
        logging.FileHandler('finetune.log')
    ]
)
logger = logging.getLogger(__name__)


def set_seed(seed=42):
    """Set all seeds for reproducibility."""
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    logger.info(f"Global seed set to {seed}")


class EMAModel:
    """Exponential Moving Average of model weights."""
    def __init__(self, model, decay=0.9999):
        self.decay = decay
        self.shadow = {}
        self.backup = {}
        for name, param in model.named_parameters():
            if param.requires_grad:
                self.shadow[name] = param.data.clone()
    
    def update(self, model):
        for name, param in model.named_parameters():
            if param.requires_grad and name in self.shadow:
                self.shadow[name].data = (
                    self.decay * self.shadow[name].data + 
                    (1 - self.decay) * param.data
                )
    
    def apply_shadow(self, model):
        for name, param in model.named_parameters():
            if name in self.shadow:
                self.backup[name] = param.data.clone()
                param.data = self.shadow[name].data
    
    def restore(self, model):
        for name, param in model.named_parameters():
            if name in self.backup:
                param.data = self.backup[name]
        self.backup = {}


class EarlyStopping:
    """Early stopping with patience."""
    def __init__(self, patience=15, min_delta=0.001):
        self.patience = patience
        self.min_delta = min_delta
        self.counter = 0
        self.best_loss = float('inf')
        self.should_stop = False
    
    def __call__(self, val_loss):
        if val_loss < self.best_loss - self.min_delta:
            self.best_loss = val_loss
            self.counter = 0
        else:
            self.counter += 1
            if self.counter >= self.patience:
                self.should_stop = True
        return self.should_stop


def compute_recovery_rate(logits, targets, ignore_idx=0):
    """Compute sequence recovery rate (accuracy)."""
    preds = logits.argmax(dim=-1)
    mask = targets != ignore_idx
    correct = ((preds == targets) & mask).sum()
    total = mask.sum()
    return (correct / total).item() if total > 0 else 0.0


def group_aware_split_indices(dataset, csv_file, val_fraction=0.1, seed=42):
    """
    Split finetune samples by biological group instead of random rows.

    This prevents leakage from duplicated/augmented samples such as reverse
    complements and from multiple site samples derived from the same target.
    If metadata has uniprot_id, that is the grouping key; otherwise the prefix
    before the first underscore in sample_id is used as a conservative fallback.
    """
    df = pd.read_csv(csv_file)
    sample_to_group = {}
    if 'sample_id' in df.columns:
        for _, row in df.iterrows():
            sample_id = str(row['sample_id'])
            if 'uniprot_id' in df.columns and pd.notna(row.get('uniprot_id')):
                group = str(row['uniprot_id'])
            else:
                group = sample_id.split('_')[0]
            sample_to_group[sample_id] = group

    grouped_indices = defaultdict(list)
    for idx, sample in enumerate(dataset.samples):
        sample_id = str(sample.get('sample_id', idx))
        group = sample_to_group.get(sample_id, sample_id.split('_')[0])
        grouped_indices[group].append(idx)

    groups = sorted(grouped_indices.keys())
    rng = random.Random(seed)
    rng.shuffle(groups)

    if len(groups) <= 1:
        indices = list(range(len(dataset)))
        cut = max(1, int(len(indices) * (1.0 - val_fraction)))
        return indices[:cut], indices[cut:]

    n_val_groups = max(1, int(round(len(groups) * val_fraction)))
    val_groups = set(groups[:n_val_groups])

    train_indices = []
    val_indices = []
    for group, indices in grouped_indices.items():
        if group in val_groups:
            val_indices.extend(indices)
        else:
            train_indices.extend(indices)

    if not train_indices or not val_indices:
        indices = list(range(len(dataset)))
        rng.shuffle(indices)
        cut = max(1, int(len(indices) * (1.0 - val_fraction)))
        return indices[:cut], indices[cut:]

    return sorted(train_indices), sorted(val_indices)


def train_epoch(model, dataloader, optimizer, criterion, scaler, device, 
                epoch, config, ema=None):
    """Train for one epoch."""
    model.train()
    
    total_loss = 0
    total_seq_loss = 0
    total_dist_loss = 0
    total_kd_loss = 0
    total_recovery = 0
    num_batches = 0
    
    accumulation_steps = getattr(config, 'accumulation_steps', 1)
    optimizer.zero_grad(set_to_none=True)
    
    pbar = tqdm(dataloader, desc=f"Epoch {epoch}")
    
    for i, batch in enumerate(pbar):
        x = batch['x'].to(device)
        edge_index = batch['edge_index'].to(device)
        batch_idx = batch['batch'].to(device)
        tgt_seq = batch['tgt_seq'].to(device)
        tgt_pos = batch['tgt_pos'].to(device)
        has_struct = batch['has_struct'].to(device)
        kd_log = batch['kd_log'].to(device)
        
        tgt_input = tgt_seq[:, :-1]
        tgt_target = tgt_seq[:, 1:]
        tgt_padding_mask = (tgt_input == 0)
        
        with autocast(device_type='cuda', enabled=config.use_amp):
            logits, pred_pos, pred_kd = model(
                x, edge_index, batch_idx, tgt_input,
                tgt_padding_mask=tgt_padding_mask, return_kd=True
            )
            
            # Multi-task loss (Seq + Struct Dist)
            loss, seq_loss, dist_loss, _ = criterion(
                logits, tgt_target, pred_pos[:, :-1], tgt_pos[:, 1:], 
                protein_pos=None, has_struct=has_struct
            )
            
            # Kd loss
            kd_mse = nn.MSELoss()(pred_kd, kd_log)
            loss = loss + 1.0 * kd_mse
            loss = loss / accumulation_steps
        
        if config.use_amp:
            scaler.scale(loss).backward()
        else:
            loss.backward()
            
        if (i + 1) % accumulation_steps == 0:
            if config.use_amp:
                scaler.unscale_(optimizer)
                torch.nn.utils.clip_grad_norm_(model.parameters(), config.max_grad_norm)
                scaler.step(optimizer)
                scaler.update()
            else:
                torch.nn.utils.clip_grad_norm_(model.parameters(), config.max_grad_norm)
                optimizer.step()
            optimizer.zero_grad(set_to_none=True)
            if ema is not None:
                ema.update(model)
        
        total_loss += loss.item() * accumulation_steps
        total_seq_loss += seq_loss.item()
        total_dist_loss += dist_loss.item()
        total_kd_loss += kd_mse.item()
        total_recovery += compute_recovery_rate(logits, tgt_target)
        num_batches += 1
        
        del x, edge_index, batch_idx, tgt_seq, tgt_pos, has_struct, kd_log, logits, pred_pos, pred_kd, loss
        pbar.set_postfix({'loss': total_loss / num_batches})
        
    gc.collect()
    torch.cuda.empty_cache()

    return {
        'loss': total_loss / num_batches,
        'seq_loss': total_seq_loss / num_batches,
        'dist_loss': total_dist_loss / num_batches,
        'kd_loss': total_kd_loss / num_batches,
        'recovery': total_recovery / num_batches
    }


@torch.no_grad()
def validate(model, dataloader, criterion, device, config):
    """Validate model."""
    model.eval()
    
    total_loss = 0
    total_seq_loss = 0
    total_dist_loss = 0
    total_kd_loss = 0
    total_recovery = 0
    num_batches = 0
    
    for batch in tqdm(dataloader, desc="Validating"):
        x = batch['x'].to(device)
        edge_index = batch['edge_index'].to(device)
        batch_idx = batch['batch'].to(device)
        tgt_seq = batch['tgt_seq'].to(device)
        tgt_pos = batch['tgt_pos'].to(device)
        has_struct = batch['has_struct'].to(device)
        kd_log = batch['kd_log'].to(device)
        
        tgt_input = tgt_seq[:, :-1]
        tgt_target = tgt_seq[:, 1:]
        tgt_padding_mask = (tgt_input == 0)
        
        with autocast(device_type='cuda', enabled=config.use_amp):
            logits, pred_pos, pred_kd = model(
                x, edge_index, batch_idx, tgt_input,
                tgt_padding_mask=tgt_padding_mask, return_kd=True
            )
            
            loss, seq_loss, dist_loss, _ = criterion(
                logits, tgt_target, pred_pos[:, :-1], tgt_pos[:, 1:], 
                protein_pos=None, has_struct=has_struct
            )
            kd_mse = nn.MSELoss()(pred_kd, kd_log)
            loss = loss + 1.0 * kd_mse
        
        total_loss += loss.item()
        total_seq_loss += seq_loss.item()
        total_dist_loss += dist_loss.item()
        total_kd_loss += kd_mse.item()
        total_recovery += compute_recovery_rate(logits, tgt_target)
        num_batches += 1
    
    return {
        'loss': total_loss / num_batches,
        'seq_loss': total_seq_loss / num_batches,
        'dist_loss': total_dist_loss / num_batches,
        'kd_loss': total_kd_loss / num_batches,
        'recovery': total_recovery / num_batches
    }


def get_phase_config(epoch, config):
    """Get training phase configuration based on epoch."""
    if epoch <= 40:
        return 'frozen', config.lr
    elif epoch <= 100:
        return 'partial', config.lr / 5
    else:
        return 'full', config.lr / 10


def main(args):
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    logger.info(f"Using device: {device}")
    
    config = FinetuneConfig()
    config.batch_size = args.batch_size
    config.epochs = args.epochs
    config.lr = args.lr
    config.accumulation_steps = args.accumulation_steps
    config.use_amp = args.use_amp
    
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    logger.info("Loading dataset...")
    full_dataset = AptaFinetuneDataset(
        args.graph_dir,
        args.csv_file,
        max_seq_len=config.max_seq_len,
        augment=True,
        use_reverse_complement=True
    )
    
    train_indices, val_indices = group_aware_split_indices(
        full_dataset,
        args.csv_file,
        val_fraction=0.1,
        seed=42,
    )
    train_dataset = Subset(full_dataset, train_indices)
    val_dataset = Subset(full_dataset, val_indices)
    logger.info(
        "Group-aware split: train=%d val=%d total=%d",
        len(train_dataset),
        len(val_dataset),
        len(full_dataset),
    )
    
    train_loader = DataLoader(
        train_dataset, batch_size=config.batch_size, shuffle=True,
        collate_fn=finetune_collate_fn, num_workers=4, pin_memory=True
    )
    val_loader = DataLoader(
        val_dataset, batch_size=config.batch_size, shuffle=False,
        collate_fn=finetune_collate_fn, num_workers=4, pin_memory=True
    )
    
    logger.info("Building model...")
    model_config = ModelConfig()
    model = AptaGen3DFinetune(model_config, dropout_finetune=0.3).to(device)
    
    if args.pretrained_ckpt and os.path.exists(args.pretrained_ckpt):
        logger.info(f"Loading pretrained weights from {args.pretrained_ckpt}")
        model.load_pretrained(args.pretrained_ckpt, strict=False)
    
    criterion = StructuralAwareLoss(lambda_seq=1.0, lambda_dist=1.0)
    scaler = GradScaler('cuda', enabled=config.use_amp)
    ema = EMAModel(model, decay=0.9999) if config.use_ema else None
    early_stopping = EarlyStopping(patience=15)
    
    history = defaultdict(list)
    best_val_loss = float('inf')
    current_phase = None
    
    for epoch in range(1, config.epochs + 1):
        phase, lr = get_phase_config(epoch, config)
        if phase != current_phase:
            current_phase = phase
            logger.info(f"\nPhase: {phase.upper()}, LR: {lr:.2e}")
            model.set_encoder_mode(phase)
            optimizer = optim.AdamW(filter(lambda p: p.requires_grad, model.parameters()), lr=lr, weight_decay=config.weight_decay)
            scheduler = optim.lr_scheduler.CosineAnnealingWarmRestarts(optimizer, T_0=10, T_mult=2)
        
        train_metrics = train_epoch(model, train_loader, optimizer, criterion, scaler, device, epoch, config, ema)
        
        if ema: ema.apply_shadow(model)
        val_metrics = validate(model, val_loader, criterion, device, config)
        if ema: ema.restore(model)
        
        scheduler.step()
        logger.info(f"Epoch {epoch}: Train Loss={train_metrics['loss']:.4f}, Val Loss={val_metrics['loss']:.4f}")
        
        for k, v in train_metrics.items(): history[f"train_{k}"].append(v)
        for k, v in val_metrics.items(): history[f"val_{k}"].append(v)
        
        if val_metrics['loss'] < best_val_loss:
            best_val_loss = val_metrics['loss']
            torch.save(model.state_dict(), output_dir / 'best_model.pt')
        
        if early_stopping(val_metrics['loss']): break
            
    torch.save(model.state_dict(), output_dir / 'final_model.pt')
    with open(output_dir / 'history.json', 'w') as f: json.dump(dict(history), f, indent=2)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--pretrained_ckpt', default='checkpoints/pretrain/best_model.pt')
    parser.add_argument('--graph_dir', default='data/finetune/processed/final_graphs')
    parser.add_argument('--csv_file', default='data/finetune/processed/finetune_metadata.csv')
    parser.add_argument('--output_dir', default='checkpoints/finetune')
    parser.add_argument('--epochs', type=int, default=200)
    parser.add_argument('--batch_size', type=int, default=4)
    parser.add_argument('--accumulation_steps', type=int, default=2)
    parser.add_argument('--lr', type=float, default=5e-5)
    parser.add_argument('--use_amp', action='store_true', default=True)
    main(args := parser.parse_args())
