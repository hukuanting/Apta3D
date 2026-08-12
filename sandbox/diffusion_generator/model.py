from __future__ import annotations

import math

import torch
import torch.nn as nn
import torch.nn.functional as F

from .config import DiffusionModelConfig


def _seq_len_to_bin(seq_len: int, bin_size: int = 5, min_len: int = 15, n_bins: int = 14) -> int:
    if seq_len <= 0:
        return 0
    idx = max(0, (int(seq_len) - min_len) // bin_size) + 1
    return min(idx, n_bins)


def _mask_probability(t: torch.Tensor, cfg: DiffusionModelConfig) -> torch.Tensor:
    denom = max(1, int(cfg.num_diffusion_steps) - 1)
    frac = t.float() / float(denom)
    return float(cfg.min_mask_prob) + frac * (float(cfg.max_mask_prob) - float(cfg.min_mask_prob))


def corrupt_tokens(
    clean_tokens: torch.Tensor,
    token_mask: torch.Tensor,
    t: torch.Tensor,
    cfg: DiffusionModelConfig,
) -> tuple[torch.Tensor, torch.Tensor]:
    """Apply masked categorical corruption for discrete diffusion training.

    Returns corrupted_tokens and corrupted_position_mask. Padding is never
    corrupted and remains pad_token_id.
    """
    if clean_tokens.ndim != 2:
        raise ValueError("clean_tokens must be [B, L]")
    probs = _mask_probability(t.to(clean_tokens.device), cfg).unsqueeze(1)
    rand = torch.rand(clean_tokens.shape, device=clean_tokens.device)
    corrupt_mask = (rand < probs) & token_mask.bool()
    corrupted = clean_tokens.clone()
    if corrupt_mask.any():
        random_repl = torch.rand(clean_tokens.shape, device=clean_tokens.device) < float(cfg.random_replace_prob)
        base_random = torch.randint(
            low=int(cfg.a_token_id),
            high=int(cfg.n_token_id) + 1,
            size=clean_tokens.shape,
            dtype=clean_tokens.dtype,
            device=clean_tokens.device,
        )
        corrupted = torch.where(corrupt_mask & random_repl, base_random, corrupted)
        corrupted = torch.where(
            corrupt_mask & ~random_repl,
            torch.full_like(corrupted, int(cfg.mask_token_id)),
            corrupted,
        )
    corrupted = torch.where(token_mask.bool(), corrupted, torch.full_like(corrupted, int(cfg.pad_token_id)))
    return corrupted, corrupt_mask


class SiteFeatureConditioner(nn.Module):
    """Lightweight node conditioner for sandbox smoke tests.

    Production integration should replace this with the frozen scorer protein
    tower dense embeddings used by the existing autoregressive generator.
    """

    def __init__(self, cfg: DiffusionModelConfig) -> None:
        super().__init__()
        in_dim = int(cfg.lock_dim) + int(cfg.esm_dim) + 3
        self.proj = nn.Sequential(
            nn.Linear(in_dim, cfg.site_dim),
            nn.LayerNorm(cfg.site_dim),
            nn.GELU(),
            nn.Dropout(cfg.dropout),
            nn.Linear(cfg.site_dim, cfg.site_dim),
            nn.LayerNorm(cfg.site_dim),
        )

    def forward(self, site: dict[str, torch.Tensor]) -> tuple[torch.Tensor, torch.Tensor]:
        x_lock = site["x_lock"]
        x_esm = site.get("x_esm")
        if x_esm is None:
            x_esm = torch.zeros((*x_lock.shape[:2], 0), dtype=x_lock.dtype, device=x_lock.device)
        pos = site["pos"]
        node_mask = site["node_mask"].bool()
        feats = torch.cat([x_lock, x_esm, pos], dim=-1)
        return self.proj(feats), node_mask


class DiffusionDenoiserLayer(nn.Module):
    def __init__(self, cfg: DiffusionModelConfig) -> None:
        super().__init__()
        self.self_ln = nn.LayerNorm(cfg.hidden_dim)
        self.self_attn = nn.MultiheadAttention(
            cfg.hidden_dim,
            cfg.num_heads,
            dropout=cfg.dropout,
            batch_first=True,
        )
        self.cross_ln = nn.LayerNorm(cfg.hidden_dim)
        self.cross_attn = nn.MultiheadAttention(
            cfg.hidden_dim,
            cfg.num_heads,
            dropout=cfg.dropout,
            batch_first=True,
            kdim=cfg.site_dim,
            vdim=cfg.site_dim,
        )
        self.ffn_ln = nn.LayerNorm(cfg.hidden_dim)
        self.ffn = nn.Sequential(
            nn.Linear(cfg.hidden_dim, cfg.dim_feedforward),
            nn.GELU(),
            nn.Dropout(cfg.dropout),
            nn.Linear(cfg.dim_feedforward, cfg.hidden_dim),
            nn.Dropout(cfg.dropout),
        )

    def forward(
        self,
        x: torch.Tensor,
        seq_padding_mask: torch.Tensor,
        site_emb: torch.Tensor,
        site_padding_mask: torch.Tensor,
    ) -> torch.Tensor:
        z = self.self_ln(x)
        self_out, _ = self.self_attn(
            z,
            z,
            z,
            key_padding_mask=seq_padding_mask,
            need_weights=False,
        )
        x = x + self_out
        z = self.cross_ln(x)
        cross_out, _ = self.cross_attn(
            z,
            site_emb,
            site_emb,
            key_padding_mask=site_padding_mask,
            need_weights=False,
        )
        x = x + cross_out
        x = x + self.ffn(self.ffn_ln(x))
        return x


class SiteConditionedDiffusionDenoiser(nn.Module):
    """Bidirectional denoiser p_theta(x_0 | x_t, t, protein_site)."""

    def __init__(self, cfg: DiffusionModelConfig) -> None:
        super().__init__()
        self.cfg = cfg
        self.token_embed = nn.Embedding(cfg.vocab_size, cfg.hidden_dim, padding_idx=cfg.pad_token_id)
        self.pos_embed = nn.Embedding(cfg.max_seq_len + 1, cfg.hidden_dim)
        self.time_embed = nn.Embedding(cfg.num_diffusion_steps, cfg.hidden_dim)
        self.length_embed = (
            nn.Embedding(cfg.length_token_bins + 1, cfg.hidden_dim)
            if bool(cfg.use_length_conditioning)
            else None
        )
        self.site_conditioner = SiteFeatureConditioner(cfg)
        self.layers = nn.ModuleList([DiffusionDenoiserLayer(cfg) for _ in range(cfg.num_layers)])
        self.final_ln = nn.LayerNorm(cfg.hidden_dim)
        self.output = nn.Linear(cfg.hidden_dim, cfg.vocab_size)

    def forward(
        self,
        noisy_tokens: torch.Tensor,
        t: torch.Tensor,
        token_mask: torch.Tensor,
        site: dict[str, torch.Tensor],
        length_bin: torch.Tensor | None = None,
    ) -> torch.Tensor:
        if noisy_tokens.ndim != 2:
            raise ValueError("noisy_tokens must be [B, L]")
        batch, seq_len = noisy_tokens.shape
        if seq_len > int(self.cfg.max_seq_len):
            raise ValueError(f"seq_len={seq_len} exceeds max_seq_len={self.cfg.max_seq_len}")

        device = noisy_tokens.device
        positions = torch.arange(seq_len, device=device).unsqueeze(0).expand(batch, seq_len)
        x = self.token_embed(noisy_tokens) + self.pos_embed(positions)
        x = x + self.time_embed(t.to(device)).unsqueeze(1)
        if self.length_embed is not None and length_bin is not None:
            x = x + self.length_embed(length_bin.to(device)).unsqueeze(1)

        site_emb, site_mask = self.site_conditioner(site)
        seq_padding_mask = ~token_mask.bool()
        site_padding_mask = ~site_mask.bool()
        for layer in self.layers:
            x = layer(x, seq_padding_mask, site_emb, site_padding_mask)
        logits = self.output(self.final_ln(x))
        logits[..., int(self.cfg.pad_token_id)] = -1e4
        logits[..., int(self.cfg.mask_token_id)] = -1e4
        return logits

    def denoising_loss(
        self,
        clean_tokens: torch.Tensor,
        token_mask: torch.Tensor,
        site: dict[str, torch.Tensor],
        length_bin: torch.Tensor | None = None,
    ) -> tuple[torch.Tensor, dict[str, float]]:
        batch = clean_tokens.size(0)
        t = torch.randint(
            low=0,
            high=int(self.cfg.num_diffusion_steps),
            size=(batch,),
            device=clean_tokens.device,
        )
        noisy, corrupt_mask = corrupt_tokens(clean_tokens, token_mask, t, self.cfg)
        logits = self(noisy, t=t, token_mask=token_mask, site=site, length_bin=length_bin)
        per_token = F.cross_entropy(
            logits.reshape(-1, logits.size(-1)),
            clean_tokens.reshape(-1),
            reduction="none",
            ignore_index=int(self.cfg.pad_token_id),
        ).view_as(clean_tokens)
        valid = token_mask.float()
        loss = (per_token * valid).sum() / valid.sum().clamp(min=1.0)
        with torch.no_grad():
            pred = logits.argmax(dim=-1)
            acc = ((pred == clean_tokens) & token_mask.bool()).float().sum() / valid.sum().clamp(min=1.0)
            corrupt_frac = corrupt_mask.float().sum() / valid.sum().clamp(min=1.0)
        return loss, {"token_acc": float(acc.detach().cpu()), "corrupt_frac": float(corrupt_frac.detach().cpu())}


@torch.no_grad()
def sample_tokens(
    model: SiteConditionedDiffusionDenoiser,
    site: dict[str, torch.Tensor],
    lengths: torch.Tensor,
    temperature: float = 1.0,
) -> torch.Tensor:
    """Iterative denoising sampler for sandbox inspection."""
    device = next(model.parameters()).device
    lengths = lengths.to(device)
    batch = int(lengths.size(0))
    max_len = int(lengths.max().item()) if batch else 1
    token_mask = torch.arange(max_len, device=device).unsqueeze(0) < lengths.unsqueeze(1)
    current = torch.full((batch, max_len), int(model.cfg.mask_token_id), dtype=torch.long, device=device)
    length_bins = torch.tensor(
        [_seq_len_to_bin(int(x.item()), n_bins=int(model.cfg.length_token_bins)) for x in lengths],
        dtype=torch.long,
        device=device,
    )
    site_dev = {k: v.to(device) for k, v in site.items()}

    for step in reversed(range(int(model.cfg.num_diffusion_steps))):
        t = torch.full((batch,), int(step), dtype=torch.long, device=device)
        logits = model(current, t=t, token_mask=token_mask, site=site_dev, length_bin=length_bins)
        probs = F.softmax(logits / max(float(temperature), 1e-6), dim=-1)
        sampled = torch.multinomial(probs.reshape(-1, probs.size(-1)), num_samples=1).view(batch, max_len)
        replace_prob = _mask_probability(t, model.cfg).unsqueeze(1)
        replace = (torch.rand_like(current.float()) < replace_prob) & token_mask
        current = torch.where(replace | (current == int(model.cfg.mask_token_id)), sampled, current)
    return torch.where(token_mask, current, torch.full_like(current, int(model.cfg.pad_token_id)))

