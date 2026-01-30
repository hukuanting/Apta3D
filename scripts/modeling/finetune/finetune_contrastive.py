"""
finetune_contrastive.py - SOTA Multi-Task Aptamer Optimization

Loss System:
1. Sequence Loss (CE): Foundation of biophysical validity.
2. Contrastive Loss (Triplet): Specificity against homologs & plasma proteins.
3. Affinity Loss (Huber): IpTM-Gated Kd regression.

Evaluation:
Composite Score = SeqLoss + (1 - Acc) + Kd_MAE
"""

import os
import sys
import gc
import math
import torch
import torch.nn as nn
import torch.optim as optim
from torch.utils.data import DataLoader, Subset
from torch.amp import GradScaler, autocast
from torch.optim.lr_scheduler import LambdaLR
import argparse
import logging
import pandas as pd
from pathlib import Path
from tqdm import tqdm
import numpy as np
import random
from copy import deepcopy

# Add project root to path
sys.path.append(str(Path(__file__).resolve().parents[3]))

from scripts.modeling.core_models import AptaGen3DFinetune
from scripts.modeling.config import FinetuneConfig
from scripts.modeling.finetune.contrastive_dataset import ContrastiveFinetuneDataset, contrastive_collate_fn
from scripts.modeling.finetune.contrastive_loss import AptamerContrastiveLoss

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.StreamHandler(),
        logging.FileHandler('finetune_contrastive.log')
    ]
)
logger = logging.getLogger(__name__)

# --- SOTA Utilities ---

def get_cosine_schedule_with_warmup(optimizer, num_warmup_steps, num_training_steps, num_cycles=0.5, last_epoch=-1):
    def lr_lambda(current_step):
        if current_step < num_warmup_steps:
            return float(current_step) / float(max(1, num_warmup_steps))
        progress = float(current_step - num_warmup_steps) / float(max(1, num_training_steps - num_warmup_steps))
        return max(0.0, 0.5 * (1.0 + math.cos(math.pi * float(num_cycles) * 2.0 * progress)))
    return LambdaLR(optimizer, lr_lambda, last_epoch)

class ModelEMA:
    def __init__(self, model, decay=0.999):
        self.ema = deepcopy(model)
        self.ema.eval()
        self.decay = decay
        for p in self.ema.parameters():
            p.requires_grad_(False)

    def update(self, model):
        with torch.no_grad():
            msd = model.state_dict()
            for k, ema_v in self.ema.state_dict().items():
                model_v = msd[k].detach()
                ema_v.copy_(ema_v * self.decay + (1. - self.decay) * model_v)

class EarlyStopping:
    """Early stopping to prevent overfitting based on composite score."""
    def __init__(self, patience=20, min_delta=0.001):
        self.patience = patience
        self.min_delta = min_delta
        self.counter = 0
        self.best_score = float('inf')
        self.early_stop = False

    def __call__(self, current_score):
        if current_score < self.best_score - self.min_delta:
            self.best_score = current_score
            self.counter = 0
        else:
            self.counter += 1
            if self.counter >= self.patience:
                self.early_stop = True
        return self.early_stop

def apply_dna_masking(token_ids, mask_prob=0.15, mask_token_id=3):
    prob_mask = torch.rand(token_ids.shape, device=token_ids.device) < mask_prob
    special_tokens = (token_ids <= 2) 
    prob_mask = prob_mask & ~special_tokens
    augmented_tokens = token_ids.clone()
    augmented_tokens[prob_mask] = mask_token_id
    return augmented_tokens

# --- Validation Logic ---

def validate(model, dataloader, criterion, seq_criterion, kd_criterion, device, config):
    model.eval()
    metrics = {'total_loss': 0, 'contrast_loss': 0, 'seq_loss': 0, 'kd_loss': 0, 'accuracy': 0, 'kd_mae': 0}
    num_batches = 0
    
    with torch.no_grad():
        for batch_pair in tqdm(dataloader, desc="Validation"):
            try:
                def to_device(d):
                    return {k: v.to(device) if hasattr(v, 'to') else v for k, v in d.items()}
                anchor_batch = to_device(batch_pair['anchor'])
                neg_batch = to_device(batch_pair['negative'])
                raw_anchor_input = anchor_batch['tgt_seq'][:, :-1]
                raw_anchor_target = anchor_batch['tgt_seq'][:, 1:]
                
                with autocast(device_type='cuda', enabled=config.use_amp):
                    logits, _, anchor_emb = model(
                        anchor_batch['x'], anchor_batch['edge_index'], anchor_batch['batch'], 
                        raw_anchor_input, return_embedding=True
                    )
                    
                    # 1. Specificity (Contrastive)
                    vec_anchor = torch.nn.functional.normalize(anchor_emb.mean(dim=1), p=2, dim=1)
                    prot_pos, mask_pos = model.protein_encoder(anchor_batch['x'], anchor_batch['edge_index'], anchor_batch['batch'])
                    vec_pos = torch.nn.functional.normalize((prot_pos * mask_pos.unsqueeze(-1)).sum(dim=1) / mask_pos.sum(dim=1, keepdim=True), p=2, dim=1)
                    prot_neg, mask_neg = model.protein_encoder(neg_batch['x'], neg_batch['edge_index'], neg_batch['batch'])
                    vec_neg = torch.nn.functional.normalize((prot_neg * mask_neg.unsqueeze(-1)).sum(dim=1) / mask_neg.sum(dim=1, keepdim=True), p=2, dim=1)
                    
                    loss_c, logs_c = criterion(vec_anchor, vec_pos, vec_neg, raw_anchor_input)
                    
                    # 2. Generation (Sequence)
                    loss_s = seq_criterion(logits.reshape(-1, logits.size(-1)), raw_anchor_target.reshape(-1))
                    
                    # 3. Affinity (Kd)
                    node_counts = (anchor_batch['tgt_seq'][:, :-1] != 0).sum(dim=1, keepdim=True).clamp(min=1)
                    pooled = anchor_emb.sum(dim=1) / node_counts
                    pred_kd = model.affinity_head(pooled)
                    
                    # IpTM Gating for Kd
                    kd_err = torch.abs(pred_kd - anchor_batch['kd_log'])
                    loss_k = (kd_criterion(pred_kd, anchor_batch['kd_log']) * anchor_batch['iptm']).mean()
                    
                    # Accuracy
                    acc = (torch.norm(vec_anchor - vec_pos, p=2, dim=1) < torch.norm(vec_anchor - vec_neg, p=2, dim=1)).float().mean().item()
                    
                metrics['total_loss'] += (1.0*loss_s + 2.0*loss_c + 1.0*loss_k).item()
                metrics['contrast_loss'] += logs_c['contrastive_loss']
                metrics['seq_loss'] += loss_s.item()
                metrics['kd_loss'] += loss_k.item()
                metrics['kd_mae'] += kd_err.mean().item()
                metrics['accuracy'] += acc
                num_batches += 1
            except torch.cuda.OutOfMemoryError:
                torch.cuda.empty_cache()
                continue
            
    return {k: v / num_batches for k, v in metrics.items()} if num_batches > 0 else metrics

# --- Training Logic ---

def train_contrastive_epoch(model, dataloader, optimizer, criterion, seq_criterion, kd_criterion,
                            scaler, scheduler, ema_model, device, epoch, config):
    model.train()
    metrics = {'total_loss': 0, 'contrast_loss': 0, 'seq_loss': 0, 'kd_loss': 0, 'accuracy': 0}
    num_batches = 0
    skip_count = 0
    
    accumulation_steps = getattr(config, 'gradient_accumulation', 1)
    optimizer.zero_grad(set_to_none=True)
    
    pbar = tqdm(dataloader, desc=f"Epoch {epoch} [Train]")
    
    for i, batch_pair in enumerate(pbar):
        try:
            def to_device(d):
                return {k: v.to(device) if hasattr(v, 'to') else v for k, v in d.items()}
            anchor_batch = to_device(batch_pair['anchor'])
            neg_batch = to_device(batch_pair['negative'])
            
            if anchor_batch['x'].shape[0] > 2500 or neg_batch['x'].shape[0] > 2500:
                skip_count += 1
                continue

            raw_anchor_input = anchor_batch['tgt_seq'][:, :-1]
            raw_anchor_target = anchor_batch['tgt_seq'][:, 1:]
            augmented_anchor_input = apply_dna_masking(raw_anchor_input, mask_prob=0.15)
            
            with autocast(device_type='cuda', enabled=config.use_amp):
                # 1. Forward
                logits, _, anchor_emb = model(
                    anchor_batch['x'], anchor_batch['edge_index'], anchor_batch['batch'], 
                    augmented_anchor_input, return_embedding=True
                )
                
                # 2. Specificity (Contrastive)
                vec_anchor = torch.nn.functional.normalize(anchor_emb.mean(dim=1), p=2, dim=1)
                prot_pos, mask_pos = model.protein_encoder(anchor_batch['x'], anchor_batch['edge_index'], anchor_batch['batch'])
                vec_pos = torch.nn.functional.normalize((prot_pos * mask_pos.unsqueeze(-1)).sum(dim=1) / mask_pos.sum(dim=1, keepdim=True), p=2, dim=1)
                prot_neg, mask_neg = model.protein_encoder(neg_batch['x'], neg_batch['edge_index'], neg_batch['batch'])
                vec_neg = torch.nn.functional.normalize((prot_neg * mask_neg.unsqueeze(-1)).sum(dim=1) / mask_neg.sum(dim=1, keepdim=True), p=2, dim=1)
                
                loss_c, logs_c = criterion(vec_anchor, vec_pos, vec_neg, raw_anchor_input)
                
                # 3. Generation (Sequence)
                loss_s = seq_criterion(logits.reshape(-1, logits.size(-1)), raw_anchor_target.reshape(-1))
                
                # 4. Affinity (Kd) - IpTM Gated
                node_counts = (anchor_batch['tgt_seq'][:, :-1] != 0).sum(dim=1, keepdim=True).clamp(min=1)
                pooled = anchor_emb.sum(dim=1) / node_counts
                pred_kd = model.affinity_head(pooled)
                loss_k = (kd_criterion(pred_kd, anchor_batch['kd_log']) * anchor_batch['iptm']).mean()
                
                # Combined Weighted Loss (SOTA Ratios)
                # Seq: 1.0, Contrastive: 2.0 (boosted), Kd: 1.0
                total_loss = (1.0 * loss_s + 2.0 * loss_c + 1.0 * loss_k) / accumulation_steps
                
            scaler.scale(total_loss).backward()
            
            if (i + 1) % accumulation_steps == 0:
                scaler.unscale_(optimizer)
                torch.nn.utils.clip_grad_norm_(model.parameters(), config.max_grad_norm)
                old_scale = scaler.get_scale()
                scaler.step(optimizer)
                scaler.update()
                if scaler.get_scale() >= old_scale:
                    # scheduler.step()  <-- Removed from batch loop
                    if ema_model is not None: ema_model.update(model)
                optimizer.zero_grad(set_to_none=True)
            
            with torch.no_grad():
                acc = (torch.norm(vec_anchor - vec_pos, p=2, dim=1) < torch.norm(vec_anchor - vec_neg, p=2, dim=1)).float().mean().item()
                
            metrics['total_loss'] += (total_loss.item() * accumulation_steps)
            metrics['contrast_loss'] += logs_c['contrastive_loss']
            metrics['seq_loss'] += loss_s.item()
            metrics['kd_loss'] += loss_k.item()
            metrics['accuracy'] += acc
            num_batches += 1
            
            pbar.set_postfix({'loss': f"{metrics['total_loss']/num_batches:.2f}", 'kd': f"{metrics['kd_loss']/num_batches:.3f}", 'acc': f"{metrics['accuracy']/num_batches:.1%}"})
            
        except torch.cuda.OutOfMemoryError:
            skip_count += 1
            torch.cuda.empty_cache()
            optimizer.zero_grad(set_to_none=True)
            continue
            
    return {k: v / num_batches for k, v in metrics.items()} if num_batches > 0 else metrics

def apply_freeze_strategy(model, epoch, current_mode):
    """
    Progressive Unfreezing Strategy:
    - Phase 1 (0-30): Freeze Encoder & Decoder Self-Attn. Train ONLY Cross-Attn & Heads.
    - Phase 2 (30-60): Unfreeze Decoder (Self-Attn).
    - Phase 3 (60+): Unfreeze last 2 layers of GNN Encoder.
    """
    new_mode = None
    if epoch < 30:
        new_mode = 'interaction_only'
    elif epoch < 60:
        new_mode = 'decoder_full'
    else:
        new_mode = 'all_dynamic'
        
    if new_mode == current_mode:
        return current_mode, False # No change
        
    logger.info(f">>> Switching Freeze Mode to: {new_mode}")
    
    # Reset all to requires_grad = True first
    for p in model.parameters():
        p.requires_grad = True
        
    if new_mode == 'interaction_only':
        # Freeze entire protein encoder
        for p in model.protein_encoder.parameters():
            p.requires_grad = False
        # Freeze decoder's embedding and self-attention, but KEEP cross-attention and projections
        for name, p in model.decoder.named_parameters():
            if 'cross_attn' not in name and 'output_proj' not in name and 'coord_proj' not in name and 'final_norm' not in name:
                p.requires_grad = False
                
    elif new_mode == 'decoder_full':
        # Freeze entire protein encoder
        for p in model.protein_encoder.parameters():
            p.requires_grad = False
        # Decoder is now fully unfrozen (default)
        
    elif new_mode == 'all_dynamic':
        # Partially unfreeze protein encoder (last 2 layers)
        for p in model.protein_encoder.geo_encoder.input_proj.parameters():
            p.requires_grad = False
        for p in model.protein_encoder.geo_encoder.layers[:-2].parameters():
            p.requires_grad = False
            
    return new_mode, True

def main():
    print(">>> AptaGen-3D Finetune Script Started (Triple-Loss + Freeze Edition)")
    parser = argparse.ArgumentParser()
    parser.add_argument('--pretrained_ckpt', required=True)
    parser.add_argument('--resume', help='Path to finetune checkpoint to resume from')
    parser.add_argument('--graph_dir', required=True)
    parser.add_argument('--csv_file', required=True)
    parser.add_argument('--easy_neg_dir', required=True)
    parser.add_argument('--hard_neg_dir')
    parser.add_argument('--hard_neg_csv')
    parser.add_argument('--output_dir', default='checkpoints/finetune_final')
    parser.add_argument('--epochs', type=int, default=100)
    parser.add_argument('--batch_size', type=int, default=1)
    parser.add_argument('--lr', type=float, default=2e-5)
    args = parser.parse_args()
    
    config = FinetuneConfig()
    config.output_dir = args.output_dir
    os.makedirs(config.output_dir, exist_ok=True)
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    
    # Dataset (Grouped Split)
    full_df = pd.read_csv(args.csv_file)
    all_uniprots = sorted(list(set([sid.split('_')[0] for sid in full_df['sample_id']])))
    random.seed(42)
    random.shuffle(all_uniprots)
    val_split_idx = max(1, int(len(all_uniprots) * 0.15))
    val_uniprots = set(all_uniprots[:val_split_idx])
    train_uniprots = set(all_uniprots[val_split_idx:])
    
    full_dataset = ContrastiveFinetuneDataset(args.graph_dir, args.csv_file, easy_neg_dir=args.easy_neg_dir, hard_neg_dir=args.hard_neg_dir, hard_neg_csv=args.hard_neg_csv)
    train_indices = [i for i, s in enumerate(full_dataset.samples) if s['sample_id'].split('_')[0] in train_uniprots]
    val_indices = [i for i, s in enumerate(full_dataset.samples) if s['sample_id'].split('_')[0] in val_uniprots]
    
    train_loader = DataLoader(Subset(full_dataset, train_indices), batch_size=args.batch_size, shuffle=True, collate_fn=contrastive_collate_fn)
    val_loader = DataLoader(Subset(full_dataset, val_indices), batch_size=args.batch_size, shuffle=False, collate_fn=contrastive_collate_fn)
    
    # Model
    model = AptaGen3DFinetune(config).to(device)
    if args.resume:
        ckpt = torch.load(args.resume, map_location=device, weights_only=False)
        model.load_state_dict(ckpt['model_state_dict'])
        start_epoch = ckpt.get('epoch', 0) + 1
    else:
        ckpt = torch.load(args.pretrained_ckpt, map_location=device, weights_only=False)
        model.load_state_dict(ckpt['model_state_dict'], strict=False)
        start_epoch = 0
    
    ema_model = ModelEMA(model)
    
    # Initialize state
    current_mode = None
    optimizer = None
    scheduler = None
    early_stopping = EarlyStopping(patience=40, min_delta=0.001)
    scaler = GradScaler('cuda', enabled=config.use_amp)
    
    criterion_c = AptamerContrastiveLoss(margin=0.5, lambda_charge=0.0) 
    criterion_s = nn.CrossEntropyLoss(ignore_index=0, label_smoothing=0.1) 
    criterion_k = nn.HuberLoss(reduction='none', delta=1.0) 
    
    best_val_score = float('inf')
    
    for epoch in range(start_epoch, args.epochs):
        # --- DYNAMIC FREEZE CHECK ---
        current_mode, changed = apply_freeze_strategy(model, epoch, current_mode)
        if changed or optimizer is None:
            # Re-group parameters that require grad
            param_optimizer = [p for p in model.parameters() if p.requires_grad]
            optimizer = optim.AdamW(param_optimizer, lr=args.lr, weight_decay=0.01)
            # Re-initialize scheduler to match new optimizer
            scheduler = optim.lr_scheduler.CosineAnnealingWarmRestarts(optimizer, T_0=20, T_mult=1, eta_min=1e-7)
            logger.info(f"Optimizer re-initialized with {len(param_optimizer)} parameter groups.")

        # Train
        train_m = train_contrastive_epoch(model, train_loader, optimizer, criterion_c, criterion_s, criterion_k, scaler, scheduler, ema_model, device, epoch, config)
        val_m = validate(ema_model.ema, val_loader, criterion_c, criterion_s, criterion_k, device, config)
        
        # Composite Evaluation Score
        current_score = val_m['seq_loss'] + val_m['kd_mae'] + (1.0 - val_m['accuracy'])
        
        logger.info(f"Epoch {epoch}: Train Acc={train_m['accuracy']:.1%} | Val Acc={val_m['accuracy']:.1%} | SeqL={val_m['seq_loss']:.3f} | KdMAE={val_m['kd_mae']:.3f}")
        
        # Scheduler step per EPOCH for WarmRestarts
        scheduler.step()
        
        if current_score < best_val_score:
            best_val_score = current_score
            torch.save({'model_state_dict': ema_model.ema.state_dict(), 'epoch': epoch, 'val_metrics': val_m, 'score': current_score}, Path(config.output_dir)/"best_finetune_model.pt")
            logger.info(f"New Best Model! Score: {current_score:.4f}")
        
        # --- EARLY STOPPING CHECK ---
        if early_stopping(current_score):
            logger.info(f"Early stopping triggered at epoch {epoch}. Best score: {best_val_score:.4f}")
            break
            
        if (epoch+1) % 10 == 0:
            torch.save({'model_state_dict': ema_model.ema.state_dict(), 'epoch': epoch}, Path(config.output_dir)/f"ema_checkpoint_epoch_{epoch}.pt")
        gc.collect()
        torch.cuda.empty_cache()

if __name__ == '__main__':
    main()
