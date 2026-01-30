"""
pretrain_structural_losses.py - DNA Structure Losses for Pretraining

Implements rotation-invariant losses to supervise DNA 3D structure prediction
during pretraining, helping the model learn DNA structural knowledge.
"""

import torch
import torch.nn as nn
import torch.nn.functional as F


class DNAStructureLoss(nn.Module):
    """
    Multi-task loss for DNA sequence and structure prediction.
    
    Loss components:
    1. Sequence CrossEntropy Loss (primary)
    2. DNA Internal Distance Matrix Loss (rotation-invariant)
    3. Optional: Coordinate MSE Loss (after alignment)
    
    The distance matrix loss ensures the model learns the relative spatial
    arrangement of DNA nucleotides, which is crucial for understanding
    protein-DNA binding.
    """
    
    def __init__(self, 
                 lambda_seq=1.0, 
                 lambda_dist=0.5, 
                 lambda_coord=0.1,
                 ignore_index=0,
                 use_distance_loss=True,
                 use_coord_loss=False):
        """
        Args:
            lambda_seq: Weight for sequence loss
            lambda_dist: Weight for distance matrix loss
            lambda_coord: Weight for coordinate MSE loss (optional)
            ignore_index: Token index to ignore in sequence loss (padding)
            use_distance_loss: Whether to use distance matrix loss
            use_coord_loss: Whether to use coordinate MSE loss (requires alignment)
        """
        super().__init__()
        self.lambda_seq = lambda_seq
        self.lambda_dist = lambda_dist
        self.lambda_coord = lambda_coord
        self.ignore_index = ignore_index
        self.use_distance_loss = use_distance_loss
        self.use_coord_loss = use_coord_loss
        
        # Loss functions
        self.seq_loss_fn = nn.CrossEntropyLoss(ignore_index=ignore_index)
        self.dist_loss_fn = nn.MSELoss(reduction='mean')
        self.coord_loss_fn = nn.MSELoss(reduction='mean')
    
    def compute_distance_matrix(self, pos, mask=None):
        """
        Compute pairwise distance matrix from coordinates.
        
        Args:
            pos: [B, L, 3] - Coordinates
            mask: [B, L] - Boolean mask (True = valid position)
        
        Returns:
            dist_mat: [B, L, L] - Pairwise distances
        """
        # pos: [B, L, 3]
        # Compute pairwise differences
        diff = pos.unsqueeze(2) - pos.unsqueeze(1)  # [B, L, L, 3]
        dist = torch.sqrt(torch.sum(diff ** 2, dim=-1) + 1e-8)  # [B, L, L]
        
        # Apply mask if provided (set invalid distances to 0)
        if mask is not None:
            # mask: [B, L] -> [B, L, 1] and [B, 1, L]
            mask_2d = mask.unsqueeze(2) & mask.unsqueeze(1)  # [B, L, L]
            dist = dist * mask_2d.float()
        
        return dist
    
    def align_structures(self, pred_pos, target_pos, mask):
        """
        Align predicted and target structures using Kabsch algorithm.
        
        This is optional - distance matrix loss is rotation-invariant,
        but coordinate loss requires alignment.
        
        Args:
            pred_pos: [B, L, 3] - Predicted coordinates
            target_pos: [B, L, 3] - Target coordinates
            mask: [B, L] - Valid position mask
        
        Returns:
            aligned_pred: [B, L, 3] - Aligned predicted coordinates
        """
        # Simple centroid alignment (for now)
        # Full Kabsch algorithm can be added if needed
        
        # Center both structures
        mask_expanded = mask.unsqueeze(-1).float()  # [B, L, 1]
        n_valid = mask_expanded.sum(dim=1, keepdim=True).clamp(min=1)  # [B, 1, 1]
        
        pred_centroid = (pred_pos * mask_expanded).sum(dim=1, keepdim=True) / n_valid
        target_centroid = (target_pos * mask_expanded).sum(dim=1, keepdim=True) / n_valid
        
        pred_centered = pred_pos - pred_centroid
        target_centered = target_pos - target_centroid
        
        # Compute rotation matrix (simplified - just translation for now)
        # Full Kabsch would compute optimal rotation
        return pred_centered + target_centroid
    
    def forward(self, 
                logits, 
                target_seq, 
                pred_pos, 
                target_pos, 
                has_structure,
                padding_mask=None):
        """
        Compute combined sequence and structure loss.
        
        Args:
            logits: [B, L, V] - Sequence logits
            target_seq: [B, L] - Target sequence tokens
            pred_pos: [B, L, 3] - Predicted DNA coordinates
            target_pos: [B, L, 3] - Target DNA coordinates
            has_structure: [B] - Binary mask (1.0 = has structure data)
            padding_mask: [B, L] - Boolean mask (True = padding token)
        
        Returns:
            total_loss: Scalar total loss
            seq_loss: Scalar sequence loss
            dist_loss: Scalar distance matrix loss
            coord_loss: Scalar coordinate loss (if enabled)
        """
        B, L, V = logits.shape
        
        # 1. Sequence Loss (always computed)
        seq_loss = self.seq_loss_fn(
            logits.reshape(-1, V), 
            target_seq.reshape(-1)
        )
        
        # 2. Structure Losses (only for samples with structure data)
        struct_mask = has_structure > 0.5  # [B] - boolean mask
        
        if not struct_mask.any() or not self.use_distance_loss:
            # No structure data or distance loss disabled
            dist_loss = torch.tensor(0.0, device=logits.device)
            coord_loss = torch.tensor(0.0, device=logits.device)
        else:
            # Filter to samples with structure
            s_pred_pos = pred_pos[struct_mask]  # [B_s, L, 3]
            s_target_pos = target_pos[struct_mask]  # [B_s, L, 3]
            
            # Create mask for valid positions (exclude SOS, EOS, PAD)
            if padding_mask is not None:
                s_mask = ~padding_mask[struct_mask]  # [B_s, L] - True for valid tokens
            else:
                s_mask = torch.ones(s_pred_pos.shape[:2], 
                                   dtype=torch.bool, 
                                   device=s_pred_pos.device)
            
            # Distance Matrix Loss (rotation-invariant)
            pred_dist = self.compute_distance_matrix(s_pred_pos, s_mask)
            target_dist = self.compute_distance_matrix(s_target_pos, s_mask)
            
            # Mask out invalid pairs
            mask_2d = s_mask.unsqueeze(2) & s_mask.unsqueeze(1)  # [B_s, L, L]
            n_valid_pairs = mask_2d.sum().clamp(min=1)
            
            dist_diff = (pred_dist - target_dist) ** 2
            dist_loss = (dist_diff * mask_2d.float()).sum() / n_valid_pairs
            
            # Optional: Coordinate Loss (requires alignment)
            if self.use_coord_loss:
                aligned_pred = self.align_structures(s_pred_pos, s_target_pos, s_mask)
                coord_diff = (aligned_pred - s_target_pos) ** 2  # [B_s, L, 3]
                coord_loss = (coord_diff * s_mask.unsqueeze(-1).float()).sum() / \
                           (s_mask.sum() * 3).clamp(min=1)
            else:
                coord_loss = torch.tensor(0.0, device=logits.device)
        
        # Total loss
        total_loss = (self.lambda_seq * seq_loss + 
                     self.lambda_dist * dist_loss + 
                     self.lambda_coord * coord_loss)
        
        return {
            'total_loss': total_loss,
            'seq_loss': seq_loss,
            'dist_loss': dist_loss,
            'coord_loss': coord_loss,
            'has_structure_samples': struct_mask.sum().item()
        }
