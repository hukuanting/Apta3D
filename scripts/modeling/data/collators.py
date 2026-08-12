"""
collators.py
============
Batch collation functions for all dataset types.

Collators are responsible for:
1. Building PyG-compatible batched graphs (protein tower inputs only).
2. Padding variable-length DNA token sequences.
3. Stacking supervision arrays (NT scores, struct proxies, fold features).
4. Routing dna_* supervision targets to separate keys — never into the
   graph batch that goes to the protein tower.
"""
from __future__ import annotations
from typing import Dict, List

import numpy as np
import torch
from torch_geometric.data import Batch, Data

from .sequence_utils import encode_dna_sequence


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _build_protein_batch(graph_items: List[dict]) -> dict:
    """Build a batched protein graph dict from a list of graph dicts.

    Only protein tower tensors are included. dna_* tensors are intentionally
    excluded — they are returned separately by the collators.
    """
    data_list = [
        Data(
            x=g["x_lock"],
            pos=g["pos"],
            edge_index=g["edge_index"],
            edge_attr=g["edge_attr"],
        )
        for g in graph_items
    ]
    b = Batch.from_data_list(data_list)
    x_lock = torch.cat([g["x_lock"] for g in graph_items], dim=0)
    esm_list = [g["x_esm"] for g in graph_items]
    if esm_list and esm_list[0].size(1) > 0:
        x_esm = torch.cat(esm_list, dim=0)
    else:
        x_esm = torch.zeros((x_lock.size(0), 0), dtype=torch.float32)
    return {
        "x_lock": x_lock,
        "x_esm": x_esm,
        "pos": b.pos,
        "edge_index": b.edge_index,
        "edge_attr": b.edge_attr,
        "batch": b.batch,
    }


def _pad_tokens(seqs: List[List[int]]) -> tuple:
    """Pad a list of token id lists to the same length.

    Returns (padded_tensor [B, L], lengths [B]).
    """
    lengths = [len(x) for x in seqs]
    max_len = max(1, max(lengths) if lengths else 1)
    out = torch.zeros((len(seqs), max_len), dtype=torch.long)
    for i, toks in enumerate(seqs):
        if toks:
            out[i, :len(toks)] = torch.tensor(toks, dtype=torch.long)
    return out, torch.tensor(lengths, dtype=torch.long)


def _pad_float(arrs: List[np.ndarray], lengths: torch.Tensor) -> tuple:
    """Pad a list of float arrays to max length.

    Returns (padded [B, L], mask [B, L]).
    """
    max_len = int(lengths.max().item()) if lengths.numel() > 0 else 1
    out = torch.zeros((len(arrs), max_len), dtype=torch.float32)
    mask = torch.zeros((len(arrs), max_len), dtype=torch.float32)
    for i, arr in enumerate(arrs):
        vals = np.asarray(arr, dtype=np.float32).reshape(-1)
        n = min(max_len, vals.size)
        if n > 0:
            out[i, :n] = torch.from_numpy(vals[:n])
            mask[i, :n] = 1.0
    return out, mask


def _stack_varlen(arrs: List[List[float]]) -> torch.Tensor:
    """Stack variable-length float lists into a tensor, zero-padding."""
    max_len = max((len(a) for a in arrs), default=0)
    if max_len == 0:
        return torch.zeros((len(arrs), 0), dtype=torch.float32)
    out = np.zeros((len(arrs), max_len), dtype=np.float32)
    for i, a in enumerate(arrs):
        vals = np.asarray(a, dtype=np.float32)
        if vals.size > 0:
            out[i, :vals.size] = vals
    return torch.from_numpy(out)


# ---------------------------------------------------------------------------
# Public collators
# ---------------------------------------------------------------------------

def collate_pretrain_pairs(batch_items: List[dict]) -> dict:
    """Collate a list of PretrainPairDataset items into a training batch.

    Returns a dict with:
    - anchor / negative: batched protein graphs
    - anchor_seq / negative_seq: padded token tensors
    - anchor_len / negative_len: sequence lengths
    - anchor_fold / negative_fold: folding feature tensors
    - anchor_nt_score / negative_nt_score: per-NT supervision scores
    - anchor_nt_mask / negative_nt_mask: valid position masks
    - anchor_aff_proxy / negative_aff_proxy: affinity proxy scalars
    - anchor_struct_proxy / negative_struct_proxy: struct proxy vectors
    - neg_bind_score: negative binding score scalars
    - hard_negative_type: list of type strings
    - anchor_ids / negative_ids: str lists for debugging
    - pdb_ids: str list for group tracking
    """
    a_tok, a_len = _pad_tokens([encode_dna_sequence(b["anchor_seq"]) for b in batch_items])
    n_tok, n_len = _pad_tokens([encode_dna_sequence(b["negative_seq"]) for b in batch_items])
    a_nt, a_nt_mask = _pad_float([b["anchor_nt_score"] for b in batch_items], a_len)
    n_nt, n_nt_mask = _pad_float([b["negative_nt_score"] for b in batch_items], n_len)
    struct_dim = len(batch_items[0]["anchor_struct_proxy"]) if batch_items else 6
    a_struct = np.stack([np.asarray(b["anchor_struct_proxy"], np.float32) for b in batch_items])
    n_struct = np.stack([np.asarray(b["negative_struct_proxy"], np.float32) for b in batch_items])
    return {
        "anchor": _build_protein_batch([b["anchor_graph"] for b in batch_items]),
        "negative": _build_protein_batch([b["negative_graph"] for b in batch_items]),
        "anchor_seq": a_tok,
        "anchor_len": a_len,
        "anchor_fold": _stack_varlen([b["anchor_fold"] for b in batch_items]),
        "negative_seq": n_tok,
        "negative_len": n_len,
        "negative_fold": _stack_varlen([b["negative_fold"] for b in batch_items]),
        "anchor_nt_score": a_nt,
        "anchor_nt_mask": a_nt_mask,
        "negative_nt_score": n_nt,
        "negative_nt_mask": n_nt_mask,
        "anchor_aff_proxy": torch.tensor([float(b["anchor_aff_proxy"]) for b in batch_items], dtype=torch.float32),
        "negative_aff_proxy": torch.tensor([float(b["negative_aff_proxy"]) for b in batch_items], dtype=torch.float32),
        "anchor_struct_proxy": torch.from_numpy(a_struct),
        "negative_struct_proxy": torch.from_numpy(n_struct),
        "neg_bind_score": torch.tensor([b["neg_bind_score"] for b in batch_items], dtype=torch.float32),
        "pair_row_ids": torch.tensor([int(b["pair_row_id"]) for b in batch_items], dtype=torch.long),
        "hard_negative_type": [b["hard_negative_type"] for b in batch_items],
        "anchor_ids": [b["anchor_id"] for b in batch_items],
        "negative_ids": [b["negative_id"] for b in batch_items],
        "pdb_ids": [b.get("pdb_id", "") for b in batch_items],
    }


def collate_finetune_positive(batch_items: List[dict]) -> dict:
    """Collate FinetunePositiveDataset items.

    Returns a dict with:
    - graph: batched protein graph
    - seq / seq_len / fold: DNA sequence tensors
    - nt_score / nt_mask: NT supervision (from dna_* graph targets)
    - struct_proxy: structure proxy vectors
    - kd_nm / has_kd_supervision: KD targets and masks
    - enable_sequence_loss / structure_loss_weight: per-sample loss flags
    - sample_ids / branch: metadata strings
    """
    tok, lengths = _pad_tokens([encode_dna_sequence(b["seq"]) for b in batch_items])
    nt_score, nt_mask = _pad_float([b["nt_score"] for b in batch_items], lengths)
    struct_np = np.stack([np.asarray(b["struct_proxy"], np.float32) for b in batch_items])
    return {
        "graph": _build_protein_batch([b["graph"] for b in batch_items]),
        "seq": tok,
        "seq_len": lengths,
        "fold": _stack_varlen([b["fold"] for b in batch_items]),
        "nt_score": nt_score,
        "nt_mask": nt_mask,
        "struct_proxy": torch.from_numpy(struct_np),
        "kd_nm": torch.tensor(
            [float(b["kd_nm"]) if np.isfinite(float(b["kd_nm"])) else 0.0 for b in batch_items],
            dtype=torch.float32,
        ),
        "has_kd_supervision": torch.tensor([b["has_kd_supervision"] for b in batch_items], dtype=torch.float32),
        "enable_sequence_loss": torch.tensor([b["enable_sequence_loss"] for b in batch_items], dtype=torch.float32),
        "enable_nt_supervision": torch.tensor([b["enable_nt_supervision"] for b in batch_items], dtype=torch.float32),
        "structure_loss_weight": torch.tensor([b["structure_loss_weight"] for b in batch_items], dtype=torch.float32),
        "has_contrastive_supervision": torch.tensor([b["has_contrastive_supervision"] for b in batch_items], dtype=torch.float32),
        "sample_ids": [b["sample_id"] for b in batch_items],
        "record_ids": [b.get("record_id", "") for b in batch_items],
        "branch": [b["branch"] for b in batch_items],
        "seq_str": [str(b["seq"]) for b in batch_items],
    }


def collate_finetune_pairs(batch_items: List[dict]) -> dict:
    """Collate FinetunePairDataset items (anchor/negative pairs).

    Returns a dict with:
    - anchor / negative: batched protein graphs
    - seq / seq_len / fold: shared DNA sequence (pair_key_sequence)
    - neg_bind_score / hard_negative_type: pair metadata
    - anchor_ids / negative_ids: str lists
    """
    tok, lengths = _pad_tokens([encode_dna_sequence(b["seq"]) for b in batch_items])
    return {
        "anchor": _build_protein_batch([b["anchor_graph"] for b in batch_items]),
        "negative": _build_protein_batch([b["negative_graph"] for b in batch_items]),
        "seq": tok,
        "seq_len": lengths,
        "fold": _stack_varlen([b["fold"] for b in batch_items]),
        "neg_bind_score": torch.tensor([b["neg_bind_score"] for b in batch_items], dtype=torch.float32),
        "pair_row_ids": torch.tensor([int(b["pair_row_id"]) for b in batch_items], dtype=torch.long),
        "hard_negative_type": [b["hard_negative_type"] for b in batch_items],
        "anchor_ids": [b["anchor_id"] for b in batch_items],
        "negative_ids": [b["negative_id"] for b in batch_items],
        "anchor_record_ids": [b.get("anchor_record_id", "") for b in batch_items],
        "seq_str": [str(b["seq"]) for b in batch_items],
    }
