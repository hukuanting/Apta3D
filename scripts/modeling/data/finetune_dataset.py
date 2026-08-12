"""
finetune_dataset.py
===================
Datasets for finetune training stages.

Stage 1 — FinetunePositiveDataset:
    One sample per positive row. Used for KD, seq-map, struct, NT supervision.

Stage 2 — FinetunePairDataset:
    Anchor/negative pairs from rcsb_real contrastive data.

Both datasets load dna_* supervision targets from the graph tensors for loss
computation, but exposing only non-dna_* tensors through the graph dict
sent to the model's protein tower (the collator handles this split).
"""
from __future__ import annotations
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import torch
from torch.utils.data import Dataset

from .sequence_utils import (
    compute_folding_features,
    normalize_nt_supervision_array,
)


# ---------------------------------------------------------------------------
# Structure proxy columns (matches pretrain)
# ---------------------------------------------------------------------------

_STRUCT_PROXY_COLS = [
    "site_flatness_pca",
    "positive_patch_score",
    "hydrophobic_patch_score",
    "na_binding_motif_proxy",
    "idr_flex_proxy",
    "offtarget_risk_score",
]


# ---------------------------------------------------------------------------
# Graph loader (finetune version)
# ---------------------------------------------------------------------------

def _load_finetune_graph(path: str) -> dict:
    """Load a finetune .pt graph, separating protein tensors from dna_* targets."""
    g = torch.load(path, map_location="cpu", weights_only=False)
    x_lock = g.get("x_lock", g.get("x")).float()
    x_esm = g.get("x_esm", torch.zeros((x_lock.size(0), 0), dtype=torch.float32)).float()
    if x_esm.ndim == 1:
        x_esm = x_esm.unsqueeze(-1)
    pos = g.get("pos", torch.zeros((x_lock.size(0), 3), dtype=torch.float32)).float()
    edge_index = g.get("edge_index", torch.zeros((2, 0), dtype=torch.long)).long()
    edge_attr = g.get("edge_attr", torch.zeros((edge_index.size(1), 45), dtype=torch.float32)).float()
    local_frames = g.get("local_frames", None)
    if local_frames is None:
        local_frames = torch.eye(3).unsqueeze(0).expand(x_lock.size(0), 3, 3).clone()

    # dna_* tensors are supervision targets — kept in the graph dict
    # but clearly separated so the collator can route them correctly.
    return {
        # Protein tower inputs
        "x_lock": x_lock,
        "x_esm": x_esm,
        "pos": pos,
        "edge_index": edge_index,
        "edge_attr": edge_attr,
        "local_frames": local_frames.float(),
        # Supervision targets (target-only, not fed to protein tower forward)
        "dna_contact_mask": g.get("dna_contact_mask", torch.zeros((0,), dtype=torch.float32)).float(),
        "dna_proximity_topk_mask": g.get("dna_proximity_topk_mask", torch.zeros((0,), dtype=torch.float32)).float(),
        "dna_base_valid_mask": g.get("dna_base_valid_mask", torch.zeros((0,), dtype=torch.float32)).float(),
    }


def _nt_targets_from_graph(graph: dict, seq_len: int) -> Tuple[np.ndarray, np.ndarray]:
    """Derive per-NT supervision score and mask from graph dna_* targets."""
    contact = normalize_nt_supervision_array(graph.get("dna_contact_mask"), seq_len)
    prox_topk = normalize_nt_supervision_array(graph.get("dna_proximity_topk_mask"), seq_len)
    valid = normalize_nt_supervision_array(graph.get("dna_base_valid_mask"), seq_len)
    if valid.size == 0:
        valid = np.ones((seq_len,), dtype=np.float32)
    score = contact + 0.5 * prox_topk
    mask = (valid > 0).astype(np.float32)
    return score.astype(np.float32), mask.astype(np.float32)


def _struct_proxy_from_row(row: pd.Series) -> np.ndarray:
    vals = [float(row.get(c, 0.0) or 0.0) for c in _STRUCT_PROXY_COLS]
    return np.asarray(vals, dtype=np.float32)


# ---------------------------------------------------------------------------
# FinetunePositiveDataset
# ---------------------------------------------------------------------------

class FinetunePositiveDataset(Dataset):
    """Single-arm positive dataset for Stage 1 finetune.

    Each row yields:
    - graph: protein tower inputs
    - aptamer sequence with folding features
    - supervision flags from metadata
    - NT targets from dna_* graph tensors (target-only)
    - KD target and struct proxy
    """

    def __init__(self, df: pd.DataFrame, enable_folding_features: bool = True) -> None:
        self.df = df.reset_index(drop=True).copy()
        self.enable_folding_features = bool(enable_folding_features)
        self._cache: Dict[str, dict] = {}

    def __len__(self) -> int:
        return len(self.df)

    def _graph(self, path: str) -> dict:
        if path not in self._cache:
            self._cache[path] = _load_finetune_graph(path)
        return self._cache[path]

    def __getitem__(self, idx: int) -> dict:
        row = self.df.iloc[idx]
        seq = str(row.get("aptamer_sequence_model", "") or "")
        graph = self._graph(str(row["graph_path"]))
        nt_score, nt_mask = _nt_targets_from_graph(graph, len(seq))
        fold: List[float] = compute_folding_features(seq) if self.enable_folding_features else []
        return {
            "graph": graph,
            "seq": seq,
            "fold": fold,
            "nt_score": nt_score,
            "nt_mask": nt_mask,
            "struct_proxy": _struct_proxy_from_row(row),
            "sample_id": str(row["sample_id"]),
            "record_id": str(row.get("parent_record_id", row.get("record_id", ""))),
            "branch": str(row.get("branch", "")),
            "kd_nm": float(row.get("kd_nm", np.nan)),
            "has_kd_supervision": float(row.get("has_kd_supervision", 0.0)),
            "enable_sequence_loss": float(row.get("enable_sequence_loss", 0.0)),
            "enable_nt_supervision": float(len(seq) > 0 and float(nt_mask.sum()) > 0),
            "structure_loss_weight": float(row.get("structure_loss_weight", 1.0)),
            "has_contrastive_supervision": float(row.get("has_contrastive_supervision", 0.0)),
            "split_group": str(row.get("split_group", "")),
        }


# ---------------------------------------------------------------------------
# FinetunePairDataset
# ---------------------------------------------------------------------------

class FinetunePairDataset(Dataset):
    """Anchor/negative pair dataset for Stage 2 finetune (rcsb_real contrastive).

    A combined lookup DataFrame (metadata + negative_samples) is used to
    resolve graph paths for both anchors and negatives.
    """

    def __init__(
        self,
        pair_df: pd.DataFrame,
        anchor_meta: pd.DataFrame,
        neg_df: pd.DataFrame,
        enable_folding_features: bool = True,
    ) -> None:
        self.df = pair_df.reset_index(drop=True).copy()
        self.enable_folding_features = bool(enable_folding_features)
        self._cache: Dict[str, dict] = {}
        self.training_phase: bool = True
        self._pair_difficulty = np.ones((len(self.df),), dtype=np.float32)

        # Build a unified sample_id → row lookup
        combined = pd.concat(
            [anchor_meta.copy(), neg_df.copy()], ignore_index=True
        ).drop_duplicates(subset=["sample_id"], keep="first")
        self._lookup = combined.set_index("sample_id")

    def __len__(self) -> int:
        return len(self.df)

    def _graph(self, path: str) -> dict:
        if path not in self._cache:
            self._cache[path] = _load_finetune_graph(path)
        return self._cache[path]

    def _get_row(self, sample_id: str) -> pd.Series:
        try:
            return self._lookup.loc[str(sample_id)]
        except KeyError:
            raise KeyError(f"sample_id {sample_id!r} not found in finetune lookup table.")

    def __getitem__(self, idx: int) -> dict:
        row = self.df.iloc[idx]
        anchor_row = self._get_row(str(row["anchor_sample_id"]))
        neg_row = self._get_row(str(row["negative_sample_id"]))
        seq = str(row.get("pair_key_sequence", "") or "")
        fold: List[float] = compute_folding_features(seq) if self.enable_folding_features else []
        return {
            "pair_row_id": int(idx),
            "anchor_graph": self._graph(str(anchor_row["graph_path"])),
            "negative_graph": self._graph(str(neg_row["graph_path"])),
            "seq": seq,
            "fold": fold,
            "anchor_id": str(row["anchor_sample_id"]),
            "negative_id": str(row["negative_sample_id"]),
            "anchor_record_id": str(anchor_row.get("parent_record_id", anchor_row.get("record_id", ""))),
            "neg_bind_score": float(row.get("negative_binding_score", 0.75)),
            "hard_negative_type": str(row.get("hard_negative_type", "unknown")),
            "split_group": str(anchor_row.get("split_group", "")),
        }

    def update_pair_difficulty(self, pair_row_ids: List[int], margins: List[float], momentum: float = 0.8) -> None:
        if not pair_row_ids or self._pair_difficulty.size == 0:
            return
        mom = float(np.clip(momentum, 0.0, 0.999))
        for row_id, margin in zip(pair_row_ids, margins):
            idx = int(row_id)
            if idx < 0 or idx >= len(self._pair_difficulty):
                continue
            hardness = 1.0 + float(max(0.0, 0.5 - margin))
            self._pair_difficulty[idx] = mom * self._pair_difficulty[idx] + (1.0 - mom) * hardness
