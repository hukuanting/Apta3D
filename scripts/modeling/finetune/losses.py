"""
losses.py - Affinity-Aware Loss Functions for AptaGen-3D Finetuning

Implements ipTM-gated Kd learning where high-confidence structures
contribute more to affinity prediction loss.
"""
import torch
import torch.nn as nn
import torch.nn.functional as F


class AffinityAwareLoss(nn.Module):
    """
    Multi-task loss combining sequence generation and affinity prediction.
    
    Components:
    1. Sequence CrossEntropy Loss (primary)
    2. Kd MSE Loss (weighted by ipTM confidence)
    
    Args:
        lambda_kd: Base weight for Kd loss
        label_smoothing: Label smoothing for sequence loss
        iptm_threshold: Minimum ipTM to include Kd loss (filter noise)
    """
    
    def __init__(self, lambda_kd=1.0, label_smoothing=0.2, iptm_threshold=0.2):
        super().__init__()
        self.lambda_kd = lambda_kd
        self.iptm_threshold = iptm_threshold
        
        self.seq_loss_fn = nn.CrossEntropyLoss(
            ignore_index=0,  # <pad> token
            label_smoothing=label_smoothing
        )
        self.kd_loss_fn = nn.MSELoss(reduction='none')  # Per-sample for weighting
    
    def forward(self, logits, targets, pred_kd, true_kd, iptm):
        """
        Args:
            logits: [B, seq_len, vocab_size] - Predicted logits
            targets: [B, seq_len] - Target token indices
            pred_kd: [B] - Predicted log10(Kd)
            true_kd: [B] - True log10(Kd)
            iptm: [B] - ipTM confidence scores
        
        Returns:
            total_loss, seq_loss, kd_loss (weighted)
        """
        # Sequence loss
        B, L, V = logits.shape
        seq_loss = self.seq_loss_fn(
            logits.reshape(-1, V),
            targets.reshape(-1)
        )
        
        # Kd loss with ipTM gating (softer gating with minimum weight)
        kd_mse = self.kd_loss_fn(pred_kd, true_kd)  # [B]
        
        # Softer gating: scale ipTM to [0.1, 1.0] range
        # All samples contribute, but high ipTM contributes more
        iptm_weight = 0.1 + 0.9 * torch.clamp((iptm - self.iptm_threshold) / (1 - self.iptm_threshold), min=0, max=1)
        weighted_kd_loss = (kd_mse * iptm_weight).mean()
        
        # Combine losses
        total_loss = seq_loss + self.lambda_kd * weighted_kd_loss
        
        return total_loss, seq_loss, weighted_kd_loss


class RDropLoss(nn.Module):
    """
    R-Drop regularization: KL divergence between two forward passes.
    
    Helps prevent overfitting by ensuring consistent predictions
    under dropout noise.
    """
    
    def __init__(self, alpha=0.5):
        super().__init__()
        self.alpha = alpha
    
    def forward(self, logits1, logits2):
        """Compute symmetric KL divergence."""
        p = F.log_softmax(logits1, dim=-1)
        q = F.log_softmax(logits2, dim=-1)
        
        kl_pq = F.kl_div(p, F.softmax(logits2, dim=-1), reduction='batchmean')
        kl_qp = F.kl_div(q, F.softmax(logits1, dim=-1), reduction='batchmean')
        
        return self.alpha * (kl_pq + kl_qp) / 2


class CombinedFinetuneLoss(nn.Module):
    """
    Complete finetuning loss with all components.
    
    Combines:
    1. AffinityAwareLoss (Seq + ipTM-gated Kd)
    2. R-Drop regularization (optional)
    """
    
    def __init__(self, lambda_kd=0.5, label_smoothing=0.2, 
                 use_rdrop=False, rdrop_alpha=0.3):
        super().__init__()
        self.affinity_loss = AffinityAwareLoss(
            lambda_kd=lambda_kd,
            label_smoothing=label_smoothing
        )
        self.use_rdrop = use_rdrop
        if use_rdrop:
            self.rdrop_loss = RDropLoss(alpha=rdrop_alpha)
    
    def forward(self, logits, targets, pred_kd, true_kd, iptm, logits2=None):
        """
        Args:
            logits: First forward pass logits
            targets: Target sequences
            pred_kd: Predicted Kd
            true_kd: True Kd
            iptm: ipTM scores
            logits2: Second forward pass logits (for R-Drop)
        """
        total_loss, seq_loss, kd_loss = self.affinity_loss(
            logits, targets, pred_kd, true_kd, iptm
        )
        
        rdrop_loss = torch.tensor(0.0, device=logits.device)
        if self.use_rdrop and logits2 is not None:
            rdrop_loss = self.rdrop_loss(logits, logits2)
            total_loss = total_loss + rdrop_loss
        
        return {
            'total_loss': total_loss,
            'seq_loss': seq_loss,
            'kd_loss': kd_loss,
            'rdrop_loss': rdrop_loss
        }
