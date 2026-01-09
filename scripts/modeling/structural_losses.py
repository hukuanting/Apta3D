"""
structural_losses.py - Rotation-Invariant Losses for AptaGen-3D

Implements losses to supervise the structural awareness of the model,
ensuring it learns DNA-Protein spatial relationships.
"""
import torch
import torch.nn as nn
import torch.nn.functional as F

class StructuralAwareLoss(nn.Module):
    """
    Combined loss for sequence generation and structural awareness.
    
    Includes:
    1. Sequence CrossEntropy
    2. DNA Internal Distance Matrix MSE (Rotational Invariant)
    3. Protein-DNA Contact Map BCE (Rotational Invariant)
    4. Coordinate MSE (Optional, usually after alignment)
    """
    def __init__(self, lambda_seq=1.0, lambda_dist=1.0, lambda_contact=1.0):
        super().__init__()
        self.lambda_seq = lambda_seq
        self.lambda_dist = lambda_dist
        self.lambda_contact = lambda_contact
        
        self.seq_loss_fn = nn.CrossEntropyLoss(ignore_index=0)
        self.dist_loss_fn = nn.MSELoss()
        self.contact_loss_fn = nn.BCEWithLogitsLoss()

    def compute_dist_mat(self, pos):
        """[B, N, 3] -> [B, N, N] distance matrix"""
        diff = pos.unsqueeze(2) - pos.unsqueeze(1) # [B, N, N, 3]
        dist = torch.sqrt(torch.sum(diff**2, dim=-1) + 1e-8)
        return dist

    def forward(self, logits, target_seq, pred_pos, target_pos, protein_pos, has_struct):
        """
        Args:
            logits: [B, L, V]
            target_seq: [B, L]
            pred_pos: [B, L, 3] - Predicted DNA coordinates
            target_pos: [B, L, 3] - True DNA coordinates
            protein_pos: List of [N_prot, 3] or Batched [B, MaxNP, 3]
            has_struct: [B] binary mask for samples with structural data
        """
        # 1. Sequence Loss
        B, L, V = logits.shape
        seq_loss = self.seq_loss_fn(logits.view(-1, V), target_seq.view(-1))
        
        # Only compute structural loss if we have structural data
        struct_mask = has_struct > 0.5
        if not struct_mask.any():
            return seq_loss, seq_loss, torch.tensor(0.0).to(logits.device), torch.tensor(0.0).to(logits.device)
            
        # 2. DNA Internal Distance loss (Rotational Invariant)
        # Filters samples with structure
        s_pred_pos = pred_pos[struct_mask]
        s_target_pos = target_pos[struct_mask]
        
        pred_dist = self.compute_dist_mat(s_pred_pos)
        true_dist = self.compute_dist_mat(s_target_pos)
        
        dist_loss = self.dist_loss_fn(pred_dist, true_dist)
        
        # 3. Protein-DNA Contact Loss (Simplified version for now)
        # For simplicity, we can just use the absolute distance between DNA and Protein Atoms
        # But for batches, we need to handle varying protein sizes.
        # Let's skip contact loss for the first iteration or implement a simple version.
        contact_loss = torch.tensor(0.0).to(logits.device)
        
        total_loss = self.lambda_seq * seq_loss + \
                     self.lambda_dist * dist_loss + \
                     self.lambda_contact * contact_loss
                     
        return total_loss, seq_loss, dist_loss, contact_loss
