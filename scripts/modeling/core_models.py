"""
core_models.py - AptaGen-3D Model Architecture (Enhanced)

Advanced features:
- Rotary Position Embeddings (RoPE)
- Gated Attention
- Layer Scale
- Stochastic Depth (DropPath)
- Gradient Checkpointing support

Optimized for RTX 5080 16GB VRAM.
"""

import torch
import torch.nn as nn
import torch.nn.functional as F
from torch_geometric.nn import TransformerConv
from torch_geometric.utils import to_dense_batch
from torch.utils.checkpoint import checkpoint
import math
from typing import Optional, Tuple

from .config import ModelConfig, NUCLEIC_ACID_VOCAB


# ============ Helper Modules ============

class DropPath(nn.Module):
    """Stochastic Depth (drop path) for regularization."""
    def __init__(self, drop_prob: float = 0.0):
        super().__init__()
        self.drop_prob = drop_prob

    def forward(self, x):
        if self.drop_prob == 0.0 or not self.training:
            return x
        keep_prob = 1 - self.drop_prob
        shape = (x.shape[0],) + (1,) * (x.ndim - 1)
        random_tensor = keep_prob + torch.rand(shape, dtype=x.dtype, device=x.device)
        random_tensor.floor_()
        return x.div(keep_prob) * random_tensor


class LayerScale(nn.Module):
    """Layer Scale for stabilized training."""
    def __init__(self, dim: int, init_value: float = 1e-4):
        super().__init__()
        self.gamma = nn.Parameter(init_value * torch.ones(dim))

    def forward(self, x):
        return x * self.gamma


class RotaryEmbedding(nn.Module):
    """Rotary Position Embedding (RoPE)."""
    def __init__(self, dim: int, max_seq_len: int = 512):
        super().__init__()
        inv_freq = 1.0 / (10000 ** (torch.arange(0, dim, 2).float() / dim))
        self.register_buffer('inv_freq', inv_freq)
        self.max_seq_len = max_seq_len
        self._build_cache(max_seq_len)

    def _build_cache(self, seq_len: int):
        t = torch.arange(seq_len, device=self.inv_freq.device)
        freqs = torch.einsum('i,j->ij', t, self.inv_freq)
        emb = torch.cat((freqs, freqs), dim=-1)
        self.register_buffer('cos_cached', emb.cos())
        self.register_buffer('sin_cached', emb.sin())

    def forward(self, x, seq_len: int):
        if seq_len > self.max_seq_len:
            self._build_cache(seq_len)
        return self.cos_cached[:seq_len], self.sin_cached[:seq_len]


def rotate_half(x):
    """Rotate half the hidden dims."""
    x1, x2 = x[..., :x.shape[-1]//2], x[..., x.shape[-1]//2:]
    return torch.cat((-x2, x1), dim=-1)


def apply_rotary_pos_emb(q, k, cos, sin):
    """Apply rotary position embedding."""
    q_embed = (q * cos) + (rotate_half(q) * sin)
    k_embed = (k * cos) + (rotate_half(k) * sin)
    return q_embed, k_embed


# ============ GNN Encoder ============

class GNNLayer(nn.Module):
    """Enhanced GNN layer with residual, normalization, and regularization."""
    def __init__(self, hidden_dim: int, heads: int = 8, dropout: float = 0.1, 
                 edge_dim: int = None, drop_path: float = 0.0, use_layer_scale: bool = True):
        super().__init__()
        
        self.conv = TransformerConv(
            hidden_dim, hidden_dim // heads,
            heads=heads,
            concat=True,
            dropout=dropout,
            # edge_dim=edge_dim  # Disabled to fix crash
        )
        self.norm1 = nn.LayerNorm(hidden_dim)
        self.norm2 = nn.LayerNorm(hidden_dim)
        
        self.ffn = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim * 4),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim * 4, hidden_dim),
            nn.Dropout(dropout)
        )
        
        self.drop_path = DropPath(drop_path) if drop_path > 0 else nn.Identity()
        
        if use_layer_scale:
            self.layer_scale1 = LayerScale(hidden_dim)
            self.layer_scale2 = LayerScale(hidden_dim)
        else:
            self.layer_scale1 = nn.Identity()
            self.layer_scale2 = nn.Identity()

    def forward(self, x, edge_index, edge_attr=None):
        # Message passing with residual
        h = self.norm1(x)
        h = self.norm1(x)
        h = self.conv(h, edge_index) # edge_attr disabled
        x = x + self.drop_path(self.layer_scale1(h))
        
        # FFN with residual
        h = self.norm2(x)
        h = self.ffn(h)
        x = x + self.drop_path(self.layer_scale2(h))
        
        return x


class GeometricEncoder(nn.Module):
    """
    Enhanced GNN Encoder for protein atomic graphs.
    
    Features:
    - Layer Scale for training stability
    - Stochastic Depth (DropPath)
    - Pre-LayerNorm architecture
    """
    def __init__(self, config: ModelConfig):
        super().__init__()
        
        # Input projection
        self.input_proj = nn.Sequential(
            nn.Linear(config.atom_feature_dim, config.hidden_dim),
            nn.LayerNorm(config.hidden_dim),
            nn.GELU(),
            nn.Dropout(config.dropout)
        )
        
        # Edge embedding (distance bins + features)
        self.edge_encoder = nn.Sequential(
            nn.Linear(config.edge_dim, config.hidden_dim),
            nn.GELU(),
            nn.Linear(config.hidden_dim, config.edge_dim)
        )
        
        # Stochastic depth decay
        dpr = [x.item() for x in torch.linspace(0, config.path_dropout, config.gnn_layers)]
        
        # GNN layers
        self.layers = nn.ModuleList([
            GNNLayer(
                config.hidden_dim,
                heads=config.gnn_heads,
                dropout=config.dropout,
                edge_dim=config.edge_dim,
                drop_path=dpr[i],
                use_layer_scale=config.use_layer_scale
            )
            for i in range(config.gnn_layers)
        ])
        
        self.final_norm = nn.LayerNorm(config.hidden_dim)
        self.hidden_dim = config.hidden_dim
        self.gradient_checkpointing = config.gradient_checkpointing

    def forward(self, x, edge_index, edge_attr=None):
        """
        Args:
            x: Node features [num_atoms, 671]
            edge_index: Graph connectivity [2, num_edges]
            edge_attr: Edge features [num_edges, edge_dim]
        """
        x = self.input_proj(x)
        
        if edge_attr is not None:
            edge_attr = self.edge_encoder(edge_attr)
        
        for layer in self.layers:
            if self.gradient_checkpointing and self.training:
                x = checkpoint(layer, x, edge_index, edge_attr, use_reentrant=False)
            else:
                x = layer(x, edge_index, edge_attr)
        
        x = self.final_norm(x)
        return x


class ProteinEncoder(nn.Module):
    """Complete Protein Encoder with pooling."""
    def __init__(self, config: ModelConfig):
        super().__init__()
        self.geo_encoder = GeometricEncoder(config)
        self.hidden_dim = config.hidden_dim

    def forward(self, atom_x, edge_index, batch, edge_attr=None, batch_size=None):
        # Encode with GNN
        node_features = self.geo_encoder(atom_x, edge_index, edge_attr)
        
        # Convert to dense batch
        if batch_size is None:
            batch_size = int(batch.max()) + 1
        
        dense, mask = to_dense_batch(node_features, batch, batch_size=batch_size)
        return dense, mask


# ============ Decoder ============

class GatedCrossAttention(nn.Module):
    """Cross-attention with gating mechanism."""
    def __init__(self, hidden_dim: int, nhead: int, dropout: float = 0.1):
        super().__init__()
        self.attn = nn.MultiheadAttention(hidden_dim, nhead, dropout=dropout, batch_first=True)
        self.gate = nn.Sequential(
            nn.Linear(hidden_dim * 2, hidden_dim),
            nn.Sigmoid()
        )

    def forward(self, query, key, value, key_padding_mask=None):
        attn_out, _ = self.attn(query, key, value, key_padding_mask=key_padding_mask)
        gate = self.gate(torch.cat([query, attn_out], dim=-1))
        return gate * attn_out


class DecoderLayer(nn.Module):
    """Enhanced decoder layer with gated attention and advanced regularization."""
    def __init__(self, config: ModelConfig, drop_path: float = 0.0):
        super().__init__()
        hidden_dim = config.hidden_dim
        nhead = config.nhead
        dropout = config.dropout
        
        # Self-attention
        self.self_attn = nn.MultiheadAttention(
            hidden_dim, nhead, dropout=config.attention_dropout, batch_first=True
        )
        
        # Cross-attention (gated)
        if config.use_gated_attention:
            self.cross_attn = GatedCrossAttention(hidden_dim, nhead, config.attention_dropout)
        else:
            self.cross_attn = nn.MultiheadAttention(
                hidden_dim, nhead, dropout=config.attention_dropout, batch_first=True
            )
        
        # Feed-forward
        self.ffn = nn.Sequential(
            nn.Linear(hidden_dim, config.dim_feedforward),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(config.dim_feedforward, hidden_dim),
            nn.Dropout(dropout)
        )
        
        # Norms
        self.norm1 = nn.LayerNorm(hidden_dim)
        self.norm2 = nn.LayerNorm(hidden_dim)
        self.norm3 = nn.LayerNorm(hidden_dim)
        
        # Regularization
        self.drop_path = DropPath(drop_path) if drop_path > 0 else nn.Identity()
        
        if config.use_layer_scale:
            self.layer_scale1 = LayerScale(hidden_dim, config.layer_scale_init)
            self.layer_scale2 = LayerScale(hidden_dim, config.layer_scale_init)
            self.layer_scale3 = LayerScale(hidden_dim, config.layer_scale_init)
        else:
            self.layer_scale1 = self.layer_scale2 = self.layer_scale3 = nn.Identity()
        
        self.use_gated = config.use_gated_attention

    def forward(self, tgt, memory, tgt_mask=None, tgt_key_padding_mask=None, 
                memory_key_padding_mask=None):
        # Self-attention
        h = self.norm1(tgt)
        h, _ = self.self_attn(h, h, h, attn_mask=tgt_mask, key_padding_mask=tgt_key_padding_mask)
        tgt = tgt + self.drop_path(self.layer_scale1(h))
        
        # Cross-attention
        h = self.norm2(tgt)
        if self.use_gated:
            h = self.cross_attn(h, memory, memory, key_padding_mask=memory_key_padding_mask)
        else:
            h, _ = self.cross_attn(h, memory, memory, key_padding_mask=memory_key_padding_mask)
        tgt = tgt + self.drop_path(self.layer_scale2(h))
        
        # FFN
        h = self.norm3(tgt)
        h = self.ffn(h)
        tgt = tgt + self.drop_path(self.layer_scale3(h))
        
        return tgt


class SequenceDecoder(nn.Module):
    """Enhanced autoregressive DNA decoder."""
    def __init__(self, config: ModelConfig):
        super().__init__()
        
        # Token embedding
        self.token_embedding = nn.Embedding(config.vocab_size, config.hidden_dim)
        
        # Position embedding
        if config.use_rotary_embedding:
            self.rotary_emb = RotaryEmbedding(config.hidden_dim // config.nhead, config.max_seq_len)
            self.pos_encoding = None
        else:
            self.rotary_emb = None
            self.pos_encoding = nn.Parameter(
                torch.randn(1, config.max_seq_len, config.hidden_dim) * 0.02
            )
        
        # Stochastic depth
        dpr = [x.item() for x in torch.linspace(0, config.path_dropout, config.decoder_layers)]
        
        # Decoder layers
        self.layers = nn.ModuleList([
            DecoderLayer(config, drop_path=dpr[i])
            for i in range(config.decoder_layers)
        ])
        
        self.final_norm = nn.LayerNorm(config.hidden_dim)
        self.output_proj = nn.Linear(config.hidden_dim, config.vocab_size)
        self.coord_proj = nn.Linear(config.hidden_dim, 3) # Predict 3D coordinates (x, y, z)
        
        self.max_seq_len = config.max_seq_len
        self.hidden_dim = config.hidden_dim
        self.nhead = config.nhead
        self.gradient_checkpointing = config.gradient_checkpointing

    def generate_causal_mask(self, seq_len: int, device):
        # bool mask for MHA compatibility with key_padding_mask (also bool)
        return torch.triu(torch.ones(seq_len, seq_len, device=device, dtype=torch.bool), diagonal=1)

    def forward(self, tgt_seq, protein_encoding, tgt_padding_mask=None, protein_padding_mask=None, return_embedding=False):
        batch_size, seq_len = tgt_seq.shape
        device = tgt_seq.device
        
        # Embeddings
        tgt_emb = self.token_embedding(tgt_seq)
        
        if self.pos_encoding is not None:
            tgt_emb = tgt_emb + self.pos_encoding[:, :seq_len, :]
        
        # Causal mask
        tgt_mask = self.generate_causal_mask(seq_len, device)
        
        # Invert protein mask
        if protein_padding_mask is not None:
            protein_attn_mask = ~protein_padding_mask
        else:
            protein_attn_mask = None
        
        # Decoder
        x = tgt_emb
        for layer in self.layers:
            if self.gradient_checkpointing and self.training:
                x = checkpoint(layer, x, protein_encoding, tgt_mask, tgt_padding_mask, protein_attn_mask, use_reentrant=False)
            else:
                x = layer(x, protein_encoding, tgt_mask, tgt_padding_mask, protein_attn_mask)
        
        x = self.final_norm(x)
        logits = self.output_proj(x)
        coords = self.coord_proj(x)  # [B, seq_len, 3] - Predicted DNA backbone coordinates
        
        if return_embedding:
            return logits, coords, x
            
        return logits, coords

    @torch.no_grad()
    def generate(self, protein_encoding, protein_mask, max_len=None, 
                 temperature=1.0, top_k=None, top_p=None, force_full_length=False):
        """Autoregressive generation with sampling strategies.
        
        Args:
            force_full_length: If True, ignore <eos> and generate exactly max_len tokens.
        """
        batch_size = protein_encoding.size(0)
        device = protein_encoding.device
        max_len = max_len or self.max_seq_len
        
        sos_id = NUCLEIC_ACID_VOCAB['<sos>']
        eos_id = NUCLEIC_ACID_VOCAB['<eos>']
        
        generated = torch.full((batch_size, 1), sos_id, dtype=torch.long, device=device)
        finished = torch.zeros(batch_size, dtype=torch.bool, device=device)
        
        for _ in range(max_len - 1):
            logits, _ = self.forward(generated, protein_encoding, protein_padding_mask=protein_mask)
            next_logits = logits[:, -1, :] / temperature
            
            # If forcing full length, mask out all special tokens: pad, eos, unk
            if force_full_length:
                for special_token in ['<pad>', '<eos>', '<unk>']:
                    special_id = NUCLEIC_ACID_VOCAB[special_token]
                    next_logits[:, special_id] = float('-inf')
            
            # Top-k filtering
            if top_k is not None:
                indices_to_remove = next_logits < torch.topk(next_logits, top_k)[0][..., -1, None]
                next_logits[indices_to_remove] = float('-inf')
            
            # Top-p (nucleus) filtering
            if top_p is not None:
                sorted_logits, sorted_indices = torch.sort(next_logits, descending=True)
                cumulative_probs = torch.cumsum(F.softmax(sorted_logits, dim=-1), dim=-1)
                sorted_indices_to_remove = cumulative_probs > top_p
                sorted_indices_to_remove[..., 1:] = sorted_indices_to_remove[..., :-1].clone()
                sorted_indices_to_remove[..., 0] = 0
                indices_to_remove = sorted_indices_to_remove.scatter(1, sorted_indices, sorted_indices_to_remove)
                next_logits[indices_to_remove] = float('-inf')
            
            probs = F.softmax(next_logits, dim=-1)
            next_token = torch.multinomial(probs, num_samples=1)
            
            # Don't update finished sequences (only if not forcing full length)
            if not force_full_length:
                next_token = torch.where(finished.unsqueeze(1), 
                                        torch.full_like(next_token, NUCLEIC_ACID_VOCAB['<pad>']),
                                        next_token)
                finished = finished | (next_token.squeeze(-1) == eos_id)
                if finished.all():
                    break
            
            generated = torch.cat([generated, next_token], dim=1)
        
        return generated


# ============ Full Model ============

class AptaGen3D(nn.Module):
    """
    AptaGen-3D: Enhanced Dual-Encoder + Cross-Attention Decoder.
    
    Designed for learning protein-DNA binding patterns.
    """
    def __init__(self, config: ModelConfig):
        super().__init__()
        self.config = config
        
        self.protein_encoder = ProteinEncoder(config)
        self.decoder = SequenceDecoder(config)
        
        # Initialize weights
        self.apply(self._init_weights)

    def _init_weights(self, module):
        if isinstance(module, nn.Linear):
            torch.nn.init.trunc_normal_(module.weight, std=0.02)
            if module.bias is not None:
                nn.init.zeros_(module.bias)
        elif isinstance(module, nn.Embedding):
            torch.nn.init.trunc_normal_(module.weight, std=0.02)
        elif isinstance(module, nn.LayerNorm):
            nn.init.ones_(module.weight)
            nn.init.zeros_(module.bias)

    def forward(self, atom_x, edge_index, batch, tgt_seq, 
                edge_attr=None, tgt_padding_mask=None, return_structure=False):
        """
        Forward pass with optional DNA structure prediction.
        
        Args:
            return_structure: If True, also return predicted DNA 3D coordinates
        
        Returns:
            logits: [B, seq_len, vocab_size] - Sequence logits
            pred_pos: [B, seq_len, 3] - Predicted DNA coordinates (if return_structure=True)
        """
        batch_size = int(batch.max()) + 1
        
        # Encode protein
        protein_encoding, protein_mask = self.protein_encoder(
            atom_x, edge_index, batch, edge_attr, batch_size
        )
        
        # Decode DNA (returns both logits and coordinates)
        logits, pred_pos = self.decoder(tgt_seq, protein_encoding, tgt_padding_mask, protein_mask)
        
        if return_structure:
            return logits, pred_pos
        return logits

    @torch.no_grad()
    def generate(self, atom_x, edge_index, batch, edge_attr=None,
                 max_len=None, temperature=1.0, top_k=None, top_p=0.9):
        batch_size = int(batch.max()) + 1
        
        protein_encoding, protein_mask = self.protein_encoder(
            atom_x, edge_index, batch, edge_attr, batch_size
        )
        
        return self.decoder.generate(
            protein_encoding, protein_mask, max_len, temperature, top_k, top_p
        )


def build_model(config: ModelConfig = None) -> AptaGen3D:
    """Build model with optional custom config."""
    if config is None:
        config = ModelConfig()
    return AptaGen3D(config)


def count_parameters(model: nn.Module) -> int:
    """Count trainable parameters."""
    return sum(p.numel() for p in model.parameters() if p.requires_grad)


# ============ Finetuning Extensions ============

class AffinityHead(nn.Module):
    """
    MLP head for predicting log10(Kd) from a protein-conditioned aptamer representation.
    
    Used as an auxiliary task during finetuning to learn affinity-aware features.
    The input must depend on both the target protein/site and the aptamer sequence;
    using protein-only pooled features would let the model learn target priors instead
    of aptamer-target binding compatibility.
    """
    def __init__(self, hidden_dim: int, dropout: float = 0.3):
        super().__init__()
        self.mlp = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim // 2, hidden_dim // 4),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim // 4, 1)
        )
    
    def forward(self, pair_repr):
        """
        Args:
            pair_repr: [B, hidden_dim] - Pooled protein-conditioned aptamer representation
        Returns:
            [B] - Predicted log10(Kd)
        """
        return self.mlp(pair_repr).squeeze(-1)


class AptaGen3DFinetune(nn.Module):
    """
    AptaGen-3D extended for finetuning with affinity prediction.
    
    Extends base model with:
    - AffinityHead for Kd prediction
    - Encoder freezing utilities
    - Multi-task forward pass
    """
    def __init__(self, config: ModelConfig, dropout_finetune: float = 0.3):
        super().__init__()
        self.config = config
        
        # Base components (same as AptaGen3D)
        self.protein_encoder = ProteinEncoder(config)
        self.decoder = SequenceDecoder(config)
        
        # Finetuning additions
        self.affinity_head = AffinityHead(config.hidden_dim, dropout_finetune)
        
        # Pooling for affinity prediction
        self.pool = nn.AdaptiveAvgPool1d(1)
        
        # Initialize weights
        self.apply(self._init_weights)
    
    def _init_weights(self, module):
        if isinstance(module, nn.Linear):
            torch.nn.init.trunc_normal_(module.weight, std=0.02)
            if module.bias is not None:
                nn.init.zeros_(module.bias)
        elif isinstance(module, nn.Embedding):
            torch.nn.init.trunc_normal_(module.weight, std=0.02)
        elif isinstance(module, nn.LayerNorm):
            nn.init.ones_(module.weight)
            nn.init.zeros_(module.bias)
    
    def load_pretrained(self, checkpoint_path: str, strict: bool = False):
        """
        Load pretrained weights from AptaGen3D checkpoint.
        
        Handles both full checkpoint dict and raw state_dict.
        """
        checkpoint = torch.load(checkpoint_path, map_location='cpu', weights_only=False)
        
        if 'model_state_dict' in checkpoint:
            state_dict = checkpoint['model_state_dict']
        else:
            state_dict = checkpoint
        
        # Load matching keys
        missing, unexpected = self.load_state_dict(state_dict, strict=strict)
        
        return {'missing': missing, 'unexpected': unexpected}
    
    def set_encoder_mode(self, mode: str = 'frozen'):
        """
        Set encoder trainability for staged finetuning.
        
        Args:
            mode: 'frozen', 'partial', or 'full'
        """
        if mode == 'frozen':
            for p in self.protein_encoder.parameters():
                p.requires_grad = False
        elif mode == 'partial':
            # First freeze all
            for p in self.protein_encoder.parameters():
                p.requires_grad = False
            # Then unfreeze last 2 GNN layers
            for p in self.protein_encoder.geo_encoder.layers[-2:].parameters():
                p.requires_grad = True
        elif mode == 'full':
            for p in self.protein_encoder.parameters():
                p.requires_grad = True
        else:
            raise ValueError(f"Unknown mode: {mode}")

    @staticmethod
    def pool_pair_embedding(sequence_embedding, tgt_seq, pad_token_id=0):
        """
        Pool decoder states into a pair-level representation.

        Decoder states are already conditioned on the protein through cross-attention,
        so this representation changes with both the protein/site and the aptamer.
        Special/padding tokens are excluded where possible to avoid length and padding
        shortcuts in Kd regression.
        """
        valid = (tgt_seq != pad_token_id) & (tgt_seq > NUCLEIC_ACID_VOCAB['<unk>'])
        valid = valid.unsqueeze(-1).float()
        denom = valid.sum(dim=1).clamp(min=1.0)
        return (sequence_embedding * valid).sum(dim=1) / denom
    
    def forward(self, atom_x, edge_index, batch, tgt_seq, 
                edge_attr=None, tgt_padding_mask=None, return_kd=True, return_embedding=False):
        """
        Forward pass with optional Kd prediction.
        
        Returns:
            logits: [B, seq_len, vocab_size]
            pred_kd: [B] (if return_kd=True)
            protein_encoding: [B, max_nodes, hidden_dim]
        """
        batch_size = int(batch.max()) + 1
        
        # Encode protein
        protein_encoding, protein_mask = self.protein_encoder(
            atom_x, edge_index, batch, edge_attr, batch_size
        )
        
        if return_embedding:
            logits, pred_pos, embedding = self.decoder(tgt_seq, protein_encoding, tgt_padding_mask, protein_mask, return_embedding=True)
            return logits, pred_pos, embedding

        if return_kd:
            logits, pred_pos, embedding = self.decoder(
                tgt_seq,
                protein_encoding,
                tgt_padding_mask,
                protein_mask,
                return_embedding=True,
            )
            pair_repr = self.pool_pair_embedding(embedding, tgt_seq)
            pred_kd = self.affinity_head(pair_repr)
            return logits, pred_pos, pred_kd

        logits, pred_pos = self.decoder(tgt_seq, protein_encoding, tgt_padding_mask, protein_mask)
        
        return logits, pred_pos
    
    @torch.no_grad()
    def generate(self, atom_x, edge_index, batch, edge_attr=None,
                 max_len=None, temperature=1.0, top_k=None, top_p=0.9, force_full_length=False):
        """Generate sequences (same as base model)."""
        batch_size = int(batch.max()) + 1
        
        protein_encoding, protein_mask = self.protein_encoder(
            atom_x, edge_index, batch, edge_attr, batch_size
        )
        
        return self.decoder.generate(
            protein_encoding, protein_mask, max_len, temperature, top_k, top_p, force_full_length
        )
