"""
contrastive_loss.py - Physics-Informed Contrastive Loss for Aptamer Specificity

This module implements the "Negative Constraint" engineering principle.
It forces the model to:
1. Discriminate between Target and Non-Target proteins (Contrastive Loss).
2. Avoid extreme physicochemical properties that lead to off-target binding (Physicochemical Penalty).
"""

import torch
import torch.nn as nn
import torch.nn.functional as F

class AptamerContrastiveLoss(nn.Module):
    """
    Compound loss function for fine-tuning aptamer specificity.
    
    Components:
    1. Triplet Margin Loss: d(Aptamer, Positive) + margin < d(Aptamer, Negative)
    2. Charge Penalty: Penalize aptamers with excessive net charge magnitude.
    """
    
    def __init__(self, margin=0.5, lambda_charge=0.1, max_charge_threshold=10.0):
        """
        Args:
            margin (float): Minimum distance margin between positive and negative pairs.
            lambda_charge (float): Weight for the charge penalty term.
            max_charge_threshold (float): Threshold above which charge is penalized.
        """
        super().__init__()
        self.margin = margin
        self.lambda_charge = lambda_charge
        self.max_charge_threshold = max_charge_threshold
        
        # Standard Triplet Loss
        self.triplet_loss_fn = nn.TripletMarginLoss(margin=margin, p=2)

    def compute_charge_penalty(self, aptamer_seq_tokens):
        """
        Estimate net charge of the aptamer sequence and penalize extremes.
        
        Engineering logic:
        - DNA backbone is negatively charged (-1 per phosphate).
        - Specific binding should rely on shape/H-bonds, not just massive charge attraction.
        - This is a heuristic estimation based on sequence length.
        
        Args:
            aptamer_seq_tokens: [Batch, SeqLen] - Token IDs
        """
        # Simple heuristic: Each nucleotide contributes ~ -1 charge (phosphate group)
        # We want to avoid aptamers that are simply "too long" or "too charged" if 
        # that charge isn't contributing to specific binding.
        
        # Count non-padding tokens
        padding_idx = 0  # Assuming 0 is padding, adjust based on vocab
        lengths = (aptamer_seq_tokens != padding_idx).sum(dim=1).float()
        
        # Net charge is roughly proportional to length (negative)
        net_charge = lengths * -1.0
        
        # We penalize if absolute charge exceeds threshold
        # This encourages "efficiency" - achieving binding with smaller/compact sequences
        # rather than long, sticky strings.
        charge_excess = F.relu(torch.abs(net_charge) - self.max_charge_threshold)
        
        return charge_excess.mean()

    def forward(self, anchor_emb, pos_emb, neg_emb, aptamer_tokens=None):
        """
        Args:
            anchor_emb: [Batch, Dim] - Embedding of the generated Aptamer
            pos_emb: [Batch, Dim] - Embedding of the Target Protein
            neg_emb: [Batch, Dim] - Embedding of the Non-Target Protein (Negative Sample)
            aptamer_tokens: [Batch, SeqLen] - Token IDs of the aptamer (for charge penalty)
        
        Returns:
            loss: Scalar loss value
            log_dict: Dictionary of loss components
        """
        # 1. Contrastive Specificity Loss
        # Force Aptamer to be closer to Target than to Non-Target
        contrastive_loss = self.triplet_loss_fn(anchor_emb, pos_emb, neg_emb)
        
        # 2. Physicochemical Constraint (Charge Penalty)
        charge_loss = torch.tensor(0.0, device=anchor_emb.device)
        if aptamer_tokens is not None and self.lambda_charge > 0:
            charge_loss = self.compute_charge_penalty(aptamer_tokens)
            
        # Total Loss
        total_loss = contrastive_loss + (self.lambda_charge * charge_loss)
        
        return total_loss, {
            "contrastive_loss": contrastive_loss.item(),
            "charge_penalty": charge_loss.item(),
            "total_loss": total_loss.item()
        }

# Example usage (for testing)
if __name__ == "__main__":
    # Mock data
    batch_size = 4
    dim = 64
    seq_len = 20
    
    criterion = AptamerContrastiveLoss()
    
    anchor = torch.randn(batch_size, dim, requires_grad=True) # Generated Aptamer
    positive = torch.randn(batch_size, dim)                   # Target Protein
    negative = torch.randn(batch_size, dim)                   # Off-target Protein
    tokens = torch.randint(0, 5, (batch_size, seq_len))       # Random sequences
    
    loss, logs = criterion(anchor, positive, negative, tokens)
    
    print("Test Run Successful:")
    print(f"Loss: {loss.item()}")
    print(f"Logs: {logs}")
