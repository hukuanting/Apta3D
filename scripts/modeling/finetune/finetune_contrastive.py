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
from scripts.modeling.finetune.contrastive_dataset_v2 import ContrastiveFinetuneDatasetV2, contrastive_collate_fn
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


def infer_dims_from_checkpoint(state_dict):
    dims = {}
    w_in = state_dict.get('protein_encoder.geo_encoder.input_proj.0.weight')
    if torch.is_tensor(w_in) and w_in.dim() == 2:
        dims['atom_feature_dim'] = int(w_in.shape[1])
        dims['hidden_dim'] = int(w_in.shape[0])
    w_edge = state_dict.get('protein_encoder.geo_encoder.edge_encoder.0.weight')
    if torch.is_tensor(w_edge) and w_edge.dim() == 2:
        dims['edge_dim'] = int(w_edge.shape[1])
    rope_cos = state_dict.get('decoder.rotary_emb.cos_cached')
    if torch.is_tensor(rope_cos) and rope_cos.dim() == 2:
        dims['max_seq_len'] = int(rope_cos.shape[0])
    return dims

def apply_dna_masking(token_ids, mask_prob=0.15, mask_token_id=3):
    prob_mask = torch.rand(token_ids.shape, device=token_ids.device) < mask_prob
    special_tokens = (token_ids <= 2) 
    prob_mask = prob_mask & ~special_tokens
    augmented_tokens = token_ids.clone()
    augmented_tokens[prob_mask] = mask_token_id
    return augmented_tokens


def _seq_repr_from_tokens(model, token_ids):
    # Sequence-only embedding (key): no protein-conditioning to avoid metric leakage.
    tok = model.decoder.token_embedding(token_ids)  # [B, L, H]
    mask = (token_ids != 0).float().unsqueeze(-1)  # pad id=0
    denom = mask.sum(dim=1).clamp(min=1.0)
    return torch.nn.functional.normalize((tok * mask).sum(dim=1) / denom, p=2, dim=1)


def _protein_repr(model, x, edge_index, batch):
    prot, prot_mask = model.protein_encoder(x, edge_index, batch)
    pooled = (prot * prot_mask.unsqueeze(-1)).sum(dim=1) / prot_mask.sum(dim=1, keepdim=True).clamp(min=1)
    return torch.nn.functional.normalize(pooled, p=2, dim=1)


def _load_split_ids(splits_dir):
    split_root = Path(splits_dir)
    train_txt = split_root / "train.txt"
    val_txt = split_root / "val.txt"
    if not train_txt.exists() or not val_txt.exists():
        return None, None
    train_ids = {ln.strip() for ln in train_txt.read_text(encoding="utf-8").splitlines() if ln.strip()}
    val_ids = {ln.strip() for ln in val_txt.read_text(encoding="utf-8").splitlines() if ln.strip()}
    return train_ids, val_ids

# --- Validation Logic ---

def validate(model, dataloader, criterion, seq_criterion, kd_criterion, device, config):
    model.eval()
    metrics = {'total_loss': 0, 'contrast_loss': 0, 'seq_loss': 0, 'kd_loss': 0, 'accuracy': 0, 'kd_mae': 0}
    num_batches = 0
    cls_correct_sum = 0.0
    cls_total_sum = 0.0
    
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
                    
                    # 1. Specificity (Contrastive) - key(sequence) vs lock(protein patch)
                    vec_seq = _seq_repr_from_tokens(model, raw_anchor_input)
                    vec_pos = _protein_repr(model, anchor_batch['x'], anchor_batch['edge_index'], anchor_batch['batch'])
                    vec_neg = _protein_repr(model, neg_batch['x'], neg_batch['edge_index'], neg_batch['batch'])
                    loss_c, logs_c = criterion(vec_seq, vec_pos, vec_neg, raw_anchor_input)
                    cls_w = anchor_batch.get('cls_weight', torch.ones_like(anchor_batch['iptm']))
                    loss_c = loss_c * cls_w.mean()
                    
                    # 2. Generation (Sequence)
                    tok_loss = seq_criterion(logits.reshape(-1, logits.size(-1)), raw_anchor_target.reshape(-1))
                    tok_loss = tok_loss.view(raw_anchor_target.shape[0], raw_anchor_target.shape[1])
                    tok_mask = (raw_anchor_target != 0).float()
                    per_seq = (tok_loss * tok_mask).sum(dim=1) / tok_mask.sum(dim=1).clamp(min=1.0)
                    seq_w = torch.ones_like(cls_w)
                    loss_s = (per_seq * seq_w).sum() / seq_w.sum().clamp(min=1e-6)
                    
                    # 3. Affinity (Kd)
                    pair_repr = model.pool_pair_embedding(anchor_emb, raw_anchor_input)
                    pred_kd = model.affinity_head(pair_repr)
                    
                    # IpTM Gating for Kd
                    kd_err = torch.abs(pred_kd - anchor_batch['kd_log'])
                    kd_w = anchor_batch.get('kd_weight', torch.ones_like(anchor_batch['iptm'])) * anchor_batch['iptm']
                    kd_den = kd_w.sum().clamp(min=1e-6)
                    loss_k = (kd_criterion(pred_kd, anchor_batch['kd_log']) * kd_w).sum() / kd_den
                    
                    # Hard ranking accuracy (non-leaky): sim(seq,pos) > sim(seq,neg)
                    sim_pos = torch.sum(vec_seq * vec_pos, dim=1)
                    sim_neg = torch.sum(vec_seq * vec_neg, dim=1)
                    cls_mask = (cls_w > 0).float()
                    batch_total = cls_mask.sum().item()
                    batch_correct = ((sim_pos > sim_neg).float() * cls_mask).sum().item()
                    
                metrics['total_loss'] += (1.0*loss_s + 2.0*loss_c + 1.0*loss_k).item()
                metrics['contrast_loss'] += loss_c.item()
                metrics['seq_loss'] += loss_s.item()
                metrics['kd_loss'] += loss_k.item()
                kd_w_mae = anchor_batch.get('kd_weight', torch.ones_like(anchor_batch['iptm']))
                mae_den = kd_w_mae.sum().clamp(min=1e-6)
                metrics['kd_mae'] += ((kd_err * kd_w_mae).sum() / mae_den).item()
                cls_total_sum += batch_total
                cls_correct_sum += batch_correct
                num_batches += 1
            except torch.cuda.OutOfMemoryError:
                torch.cuda.empty_cache()
                continue
    if num_batches > 0:
        out = {k: v / num_batches for k, v in metrics.items()}
        out['cls_eval_samples'] = cls_total_sum
        out['accuracy'] = (cls_correct_sum / cls_total_sum) if cls_total_sum > 0 else float('nan')
        return out
    return metrics

# --- Training Logic ---

def train_contrastive_epoch(model, dataloader, optimizer, criterion, seq_criterion, kd_criterion,
                            scaler, scheduler, ema_model, device, epoch, config,
                            dna_mask_prob=0.15, scheduler_step_per_batch=False,
                            w_seq=1.0, w_contrast=2.0, w_kd=2.0):
    model.train()
    metrics = {'total_loss': 0, 'contrast_loss': 0, 'seq_loss': 0, 'kd_loss': 0, 'accuracy': 0}
    num_batches = 0
    skip_count = 0
    cls_correct_sum = 0.0
    cls_total_sum = 0.0
    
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
            augmented_anchor_input = apply_dna_masking(raw_anchor_input, mask_prob=dna_mask_prob)
            
            with autocast(device_type='cuda', enabled=config.use_amp):
                # 1. Forward
                logits, _, anchor_emb = model(
                    anchor_batch['x'], anchor_batch['edge_index'], anchor_batch['batch'], 
                    augmented_anchor_input, return_embedding=True
                )
                
                # 2. Specificity (Contrastive) - key(sequence) vs lock(protein patch)
                vec_seq = _seq_repr_from_tokens(model, raw_anchor_input)
                vec_pos = _protein_repr(model, anchor_batch['x'], anchor_batch['edge_index'], anchor_batch['batch'])
                vec_neg = _protein_repr(model, neg_batch['x'], neg_batch['edge_index'], neg_batch['batch'])
                loss_c, logs_c = criterion(vec_seq, vec_pos, vec_neg, raw_anchor_input)
                cls_w = anchor_batch.get('cls_weight', torch.ones_like(anchor_batch['iptm']))
                loss_c = loss_c * cls_w.mean()
                
                # 3. Generation (Sequence)
                tok_loss = seq_criterion(logits.reshape(-1, logits.size(-1)), raw_anchor_target.reshape(-1))
                tok_loss = tok_loss.view(raw_anchor_target.shape[0], raw_anchor_target.shape[1])
                tok_mask = (raw_anchor_target != 0).float()
                per_seq = (tok_loss * tok_mask).sum(dim=1) / tok_mask.sum(dim=1).clamp(min=1.0)
                seq_w = torch.ones_like(cls_w)
                loss_s = (per_seq * seq_w).sum() / seq_w.sum().clamp(min=1e-6)
                
                # 4. Affinity (Kd) - IpTM Gated
                pair_repr = model.pool_pair_embedding(anchor_emb, raw_anchor_input)
                pred_kd = model.affinity_head(pair_repr)
                kd_w = anchor_batch.get('kd_weight', torch.ones_like(anchor_batch['iptm'])) * anchor_batch['iptm']
                kd_den = kd_w.sum().clamp(min=1e-6)
                loss_k = (kd_criterion(pred_kd, anchor_batch['kd_log']) * kd_w).sum() / kd_den
                
                # Combined Weighted Loss
                total_loss = (w_seq * loss_s + w_contrast * loss_c + w_kd * loss_k) / accumulation_steps
                
            scaler.scale(total_loss).backward()
            
            if (i + 1) % accumulation_steps == 0:
                scaler.unscale_(optimizer)
                torch.nn.utils.clip_grad_norm_(model.parameters(), config.max_grad_norm)
                old_scale = scaler.get_scale()
                scaler.step(optimizer)
                scaler.update()
                if scaler.get_scale() >= old_scale:
                    if scheduler is not None and scheduler_step_per_batch:
                        scheduler.step()
                    if ema_model is not None: ema_model.update(model)
                optimizer.zero_grad(set_to_none=True)
            
            with torch.no_grad():
                sim_pos = torch.sum(vec_seq * vec_pos, dim=1)
                sim_neg = torch.sum(vec_seq * vec_neg, dim=1)
                cls_mask = (cls_w > 0).float()
                batch_total = cls_mask.sum().item()
                batch_correct = ((sim_pos > sim_neg).float() * cls_mask).sum().item()
                
            metrics['total_loss'] += (total_loss.item() * accumulation_steps)
            metrics['contrast_loss'] += loss_c.item()
            metrics['seq_loss'] += loss_s.item()
            metrics['kd_loss'] += loss_k.item()
            cls_total_sum += batch_total
            cls_correct_sum += batch_correct
            num_batches += 1
            run_acc = (cls_correct_sum / cls_total_sum) if cls_total_sum > 0 else float('nan')
            
            pbar.set_postfix({'loss': f"{metrics['total_loss']/num_batches:.2f}", 'kd': f"{metrics['kd_loss']/num_batches:.3f}", 'acc': f"{run_acc:.1%}" if not math.isnan(run_acc) else "n/a"})
            
        except torch.cuda.OutOfMemoryError:
            skip_count += 1
            torch.cuda.empty_cache()
            optimizer.zero_grad(set_to_none=True)
            continue
    if num_batches > 0:
        out = {k: v / num_batches for k, v in metrics.items()}
        out['cls_eval_samples'] = cls_total_sum
        out['accuracy'] = (cls_correct_sum / cls_total_sum) if cls_total_sum > 0 else float('nan')
        return out
    return metrics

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
    parser.add_argument('--hard_neg_dir')
    parser.add_argument('--hard_neg_csv')
    parser.add_argument('--output_dir', default='checkpoints/finetune_final')
    parser.add_argument('--epochs', type=int, default=300)
    parser.add_argument('--batch_size', type=int, default=1)
    parser.add_argument('--lr', type=float, default=2e-5)
    parser.add_argument('--max_lr', type=float, default=5e-5)
    parser.add_argument('--scheduler', type=str, default='cosine_warmup',
                        choices=['cosine_warmup', 'one_cycle', 'warm_restarts'])
    parser.add_argument('--warmup_epochs', type=int, default=10)
    parser.add_argument('--grad_accum', type=int, default=4)
    parser.add_argument('--early_patience', type=int, default=60)
    parser.add_argument('--early_min_delta', type=float, default=0.001)
    parser.add_argument('--label_smoothing', type=float, default=0.2)
    parser.add_argument('--dna_mask_prob', type=float, default=0.15)
    # Strong augmentation knobs
    parser.add_argument('--coord_noise_std', type=float, default=0.2)
    parser.add_argument('--edge_dropout', type=float, default=0.2)
    parser.add_argument('--feature_mask_prob', type=float, default=0.2)
    parser.add_argument('--rot_prob', type=float, default=0.7)
    parser.add_argument('--trans_std', type=float, default=1.0)
    parser.add_argument('--esm2_dropout_prob', type=float, default=0.15)
    parser.add_argument('--esm2_dropout_mode', type=str, default='node', choices=['node', 'feature'])
    parser.add_argument('--esm2_scale', type=float, default=1.0)
    parser.add_argument('--physchem_noise_std', type=float, default=0.02)
    parser.add_argument('--seq_mutation_prob', type=float, default=0.01)
    # Loss weights
    parser.add_argument('--w_seq', type=float, default=1.0)
    parser.add_argument('--w_contrast', type=float, default=2.0)
    parser.add_argument('--w_kd', type=float, default=2.0)
    parser.add_argument('--curriculum', action='store_true', help='Use staged task-weight curriculum.')
    parser.add_argument('--num_workers', type=int, default=0)
    parser.add_argument('--prefetch_factor', type=int, default=2)
    parser.add_argument('--persistent_workers', action='store_true')
    parser.add_argument('--physchem_dim', type=int, default=-1, help='Augmentation split: physical feature width. -1 means auto.')
    parser.add_argument('--esm2_dim', type=int, default=-1, help='Augmentation split: esm feature width. -1 means auto.')
    parser.add_argument('--splits_dir', type=str, default='', help='Optional directory with train.txt/val.txt generated by build pipeline.')
    parser.add_argument('--use_reverse_complement', action='store_true', help='Enable reverse-complement augmentation (off by default).')
    args = parser.parse_args()

    ckpt = torch.load(args.resume if args.resume else args.pretrained_ckpt, map_location='cpu', weights_only=False)
    state_dict = ckpt.get('model_state_dict', ckpt)
    inferred = infer_dims_from_checkpoint(state_dict)

    config = FinetuneConfig()
    if 'atom_feature_dim' in inferred:
        config.atom_feature_dim = inferred['atom_feature_dim']
    if 'hidden_dim' in inferred:
        config.hidden_dim = inferred['hidden_dim']
    if 'edge_dim' in inferred:
        config.edge_dim = inferred['edge_dim']
    if 'max_seq_len' in inferred:
        config.max_seq_len = inferred['max_seq_len']

    config.gradient_accumulation = args.grad_accum
    config.max_grad_norm = 1.0
    config.output_dir = args.output_dir
    os.makedirs(config.output_dir, exist_ok=True)
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')

    if args.physchem_dim > 0:
        physchem_dim = args.physchem_dim
    elif config.atom_feature_dim == 93:
        physchem_dim = 29
    elif config.atom_feature_dim == 671:
        physchem_dim = 31
    else:
        physchem_dim = min(31, config.atom_feature_dim)
    esm2_dim = args.esm2_dim if args.esm2_dim > 0 else max(0, config.atom_feature_dim - physchem_dim)
    logger.info(f"Inferred dims: atom_feature_dim={config.atom_feature_dim}, edge_dim={config.edge_dim}, hidden_dim={config.hidden_dim}")
    logger.info(f"Aug split dims: physchem_dim={physchem_dim}, esm2_dim={esm2_dim}")
    
    # Dataset (Grouped Split)
    full_df = pd.read_csv(args.csv_file)
    if 'uniprot_id' in full_df.columns:
        full_df['uniprot_id'] = full_df['uniprot_id'].astype(str)
    else:
        full_df['uniprot_id'] = full_df['sample_id'].astype(str).str.split('_').str[0]
    all_uniprots = sorted(list(set(full_df['uniprot_id'].tolist())))
    random.seed(42)
    random.shuffle(all_uniprots)
    val_split_idx = max(1, int(len(all_uniprots) * 0.15))
    val_uniprots = set(all_uniprots[:val_split_idx])
    train_uniprots = set(all_uniprots[val_split_idx:])
    logger.info(f"Split proteins: train={len(train_uniprots)} val={len(val_uniprots)} total={len(all_uniprots)}")
    if 'source_group' in full_df.columns:
        logger.info(f"source_group counts: {full_df['source_group'].value_counts().to_dict()}")
    if 'evidence_tier' in full_df.columns:
        logger.info(f"evidence_tier counts: {full_df['evidence_tier'].value_counts().to_dict()}")
    
    augment_config = {
        'coord_noise_std': args.coord_noise_std,
        'edge_dropout': args.edge_dropout,
        'feature_mask_prob': args.feature_mask_prob,
        'rot_prob': args.rot_prob,
        'trans_std': args.trans_std,
        'esm2_dropout_prob': args.esm2_dropout_prob,
        'esm2_dropout_mode': args.esm2_dropout_mode,
        'esm2_scale': args.esm2_scale,
        'physchem_noise_std': args.physchem_noise_std,
        'seq_mutation_prob': args.seq_mutation_prob,
        'physchem_dim': physchem_dim,
        'esm2_dim': esm2_dim
    }

    full_dataset = ContrastiveFinetuneDatasetV2(
        args.graph_dir, args.csv_file,
        hard_neg_dir=args.hard_neg_dir, hard_neg_csv=args.hard_neg_csv,
        max_seq_len=config.max_seq_len,
        use_reverse_complement=bool(args.use_reverse_complement),
        augment_config=augment_config
    )
    sid_to_uni = {str(r['sample_id']): str(r['uniprot_id']) for _, r in full_df.iterrows()}
    # Keep only samples that have hard negatives
    hard_neg_ids = set(full_dataset.sample_to_hard_negs.keys())
    split_train_ids, split_val_ids = (None, None)
    if args.splits_dir:
        split_train_ids, split_val_ids = _load_split_ids(args.splits_dir)
        if split_train_ids is None or split_val_ids is None:
            logger.warning("splits_dir provided but train/val split files are missing. Falling back to grouped split.")

    if split_train_ids is not None and split_val_ids is not None:
        train_indices = [i for i, s in enumerate(full_dataset.samples) if s['sample_id'] in split_train_ids and s['sample_id'] in hard_neg_ids]
        val_indices = [i for i, s in enumerate(full_dataset.samples) if s['sample_id'] in split_val_ids and s['sample_id'] in hard_neg_ids]
        logger.info(f"Using predefined split files from {args.splits_dir}")
    else:
        # Stratified by cls-capable proteins to avoid val sets without site-supervision anchors.
        df_split = full_df.copy()
        df_split['sample_id'] = df_split['sample_id'].astype(str)
        if 'sample_weight_cls' in df_split.columns:
            df_split['has_cls'] = (pd.to_numeric(df_split['sample_weight_cls'], errors='coerce').fillna(0.0) > 0).astype(int)
        else:
            df_split['has_cls'] = 1
        uni_cls = df_split.groupby('uniprot_id')['has_cls'].max().to_dict()
        cls_uniprots = [u for u in all_uniprots if int(uni_cls.get(u, 0)) == 1]
        non_cls_uniprots = [u for u in all_uniprots if int(uni_cls.get(u, 0)) == 0]
        random.seed(42)
        random.shuffle(cls_uniprots)
        random.shuffle(non_cls_uniprots)
        val_cls_n = max(1, int(len(cls_uniprots) * 0.15)) if len(cls_uniprots) > 1 else len(cls_uniprots)
        val_non_n = max(1, int(len(non_cls_uniprots) * 0.15)) if len(non_cls_uniprots) > 1 else len(non_cls_uniprots)
        val_uniprots = set(cls_uniprots[:val_cls_n] + non_cls_uniprots[:val_non_n])
        train_uniprots = set(all_uniprots) - val_uniprots
        train_indices = [i for i, s in enumerate(full_dataset.samples)
                         if sid_to_uni.get(s['sample_id'], s['sample_id'].split('_')[0]) in train_uniprots and s['sample_id'] in hard_neg_ids]
        val_indices = [i for i, s in enumerate(full_dataset.samples)
                       if sid_to_uni.get(s['sample_id'], s['sample_id'].split('_')[0]) in val_uniprots and s['sample_id'] in hard_neg_ids]
    
    dl_kwargs = {
        "batch_size": args.batch_size,
        "collate_fn": contrastive_collate_fn,
        "num_workers": max(0, int(args.num_workers)),
    }
    if int(args.num_workers) > 0:
        dl_kwargs["prefetch_factor"] = max(2, int(args.prefetch_factor))
        dl_kwargs["persistent_workers"] = bool(args.persistent_workers)
    train_loader = DataLoader(Subset(full_dataset, train_indices), shuffle=True, **dl_kwargs)
    val_loader = DataLoader(Subset(full_dataset, val_indices), shuffle=False, **dl_kwargs)
    if len(train_loader) == 0:
        raise RuntimeError("Empty train_loader after split/filter; no samples with hard negatives in train split.")
    if len(val_loader) == 0:
        raise RuntimeError("Empty val_loader after split/filter; no samples with hard negatives in val split.")
    train_cls = sum(1 for i in train_indices if float(full_dataset.samples[i].get('sample_weight_cls', 1.0)) > 0.0)
    val_cls = sum(1 for i in val_indices if float(full_dataset.samples[i].get('sample_weight_cls', 1.0)) > 0.0)
    logger.info(f"Split samples after hard-neg filter: train={len(train_indices)} (cls>0: {train_cls}), val={len(val_indices)} (cls>0: {val_cls})")
    steps_per_epoch = max(1, len(train_loader) // max(1, config.gradient_accumulation))
    
    # Model
    model = AptaGen3DFinetune(config).to(device)
    if args.resume:
        ckpt = torch.load(args.resume, map_location=device, weights_only=False)
        model.load_state_dict(ckpt['model_state_dict'])
        start_epoch = ckpt.get('epoch', 0) + 1
    else:
        ckpt = torch.load(args.pretrained_ckpt, map_location=device, weights_only=False)
        src_state = ckpt['model_state_dict'] if isinstance(ckpt, dict) and 'model_state_dict' in ckpt else ckpt
        dst_state = model.state_dict()
        # Robust partial load for cross-stage checkpoints:
        # strict=False still errors on same-key shape mismatch (e.g. RoPE cache length).
        loadable = {}
        skipped_shape = []
        for k, v in src_state.items():
            if k not in dst_state:
                continue
            dv = dst_state[k]
            if torch.is_tensor(v) and torch.is_tensor(dv) and tuple(v.shape) == tuple(dv.shape):
                loadable[k] = v
            else:
                skipped_shape.append(k)
        missing, unexpected = model.load_state_dict(loadable, strict=False)
        if skipped_shape:
            logger.warning(
                "Skipped %d pretrained keys due to shape mismatch (showing up to 10): %s",
                len(skipped_shape),
                skipped_shape[:10],
            )
        logger.info(
            "Pretrained partial load: loaded=%d missing=%d unexpected=%d",
            len(loadable),
            len(missing),
            len(unexpected),
        )
        start_epoch = 0
    
    ema_model = ModelEMA(model)
    
    # Initialize state
    current_mode = None
    optimizer = None
    scheduler = None
    scheduler_step_per_batch = False
    early_stopping = EarlyStopping(patience=args.early_patience, min_delta=args.early_min_delta)
    scaler = GradScaler('cuda', enabled=config.use_amp)
    
    criterion_c = AptamerContrastiveLoss(margin=0.5, lambda_charge=0.0) 
    criterion_s = nn.CrossEntropyLoss(ignore_index=0, label_smoothing=args.label_smoothing, reduction='none') 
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
            total_steps = steps_per_epoch * args.epochs
            warmup_steps = int(args.warmup_epochs * steps_per_epoch)
            scheduler_step_per_batch = False
            if args.scheduler == 'cosine_warmup':
                scheduler = get_cosine_schedule_with_warmup(
                    optimizer, num_warmup_steps=warmup_steps, num_training_steps=total_steps
                )
                scheduler_step_per_batch = True
            elif args.scheduler == 'one_cycle':
                pct_start = warmup_steps / total_steps if total_steps > 0 else 0.1
                scheduler = optim.lr_scheduler.OneCycleLR(
                    optimizer, max_lr=args.max_lr, total_steps=total_steps, pct_start=pct_start
                )
                scheduler_step_per_batch = True
            else:
                scheduler = optim.lr_scheduler.CosineAnnealingWarmRestarts(optimizer, T_0=20, T_mult=1, eta_min=1e-7)
                scheduler_step_per_batch = False
            logger.info(f"Optimizer re-initialized with {len(param_optimizer)} parameter groups. Scheduler={args.scheduler}")

        # Task curriculum: stabilize seq first, then ramp kd/contrastive.
        if args.curriculum:
            p = epoch / max(1, args.epochs - 1)
            if p < 0.1:
                w_seq_eff = args.w_seq
                w_contrast_eff = args.w_contrast * 0.25
                w_kd_eff = args.w_kd * 0.50
            elif p < 0.3:
                w_seq_eff = args.w_seq
                w_contrast_eff = args.w_contrast * 0.60
                w_kd_eff = args.w_kd * 0.80
            else:
                w_seq_eff = args.w_seq
                w_contrast_eff = args.w_contrast
                w_kd_eff = args.w_kd
        else:
            w_seq_eff = args.w_seq
            w_contrast_eff = args.w_contrast
            w_kd_eff = args.w_kd

        # Train
        train_m = train_contrastive_epoch(
            model, train_loader, optimizer, criterion_c, criterion_s, criterion_k,
            scaler, scheduler, ema_model, device, epoch, config,
            dna_mask_prob=args.dna_mask_prob, scheduler_step_per_batch=scheduler_step_per_batch,
            w_seq=w_seq_eff, w_contrast=w_contrast_eff, w_kd=w_kd_eff
        )
        val_m = validate(ema_model.ema, val_loader, criterion_c, criterion_s, criterion_k, device, config)
        
        # Composite Evaluation Score (use same weighting as loss, but with kd_mae)
        val_acc = val_m.get('accuracy', float('nan'))
        cls_eval_samples = float(val_m.get('cls_eval_samples', 0.0))
        if math.isnan(val_acc) or cls_eval_samples <= 0:
            contrast_term = 0.0
            logger.warning("Validation split has no cls-capable samples; contrastive metric is excluded from checkpoint score.")
        else:
            contrast_term = args.w_contrast * (1.0 - val_acc)
        current_score = (args.w_seq * val_m['seq_loss']) + (args.w_kd * val_m['kd_mae']) + contrast_term
        
        logger.info(
            f"Epoch {epoch}: Train Acc={train_m['accuracy']:.1%} | Val Acc={val_m['accuracy']:.1%} | "
            f"SeqL={val_m['seq_loss']:.3f} | KdMAE={val_m['kd_mae']:.3f} | "
            f"w(seq/ctr/kd)=({w_seq_eff:.2f}/{w_contrast_eff:.2f}/{w_kd_eff:.2f})"
        )
        
        # Scheduler step per EPOCH if needed
        if scheduler is not None and not scheduler_step_per_batch:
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
