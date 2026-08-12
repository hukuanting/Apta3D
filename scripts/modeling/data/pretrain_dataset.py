"""
pretrain_dataset.py
===================
Dataset for pretrain contrastive pair training.

Key design choices:
- Anchor-mode sampling: each __len__ slot is an anchor; negatives are sampled
  dynamically each epoch (avoids pre-expanding all pairs).
- Graph cache: LRU-like eviction prevents OOM on large datasets (173K graphs).
- NT supervision: loaded once at construction from the nt_supervision.parquet.
- dna_* tensors are NOT loaded here — they live in the graph but are
  consumed only by the collator / loss (never as primary model input).
"""
from __future__ import annotations
import random
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pandas as pd
import torch
from torch.utils.data import Dataset

from .sequence_utils import (
    compute_folding_features,
    augment_dna_sequence,
    normalize_nt_supervision_array,
)


# ---------------------------------------------------------------------------
# Negative type canonicalization
# ---------------------------------------------------------------------------

_NEG_TYPE_MAP = {
    "other_dna_site": "other_dna_site",
    "same_pdb_other_site_strict": "other_dna_site",
    "same_pdb_other_site_relaxed": "other_dna_site",
    "same_pdb_risk_relaxed": "other_dna_site",
    "same_pdb_best_effort_decoy": "other_dna_site",
    "adsorption_surface": "adsorption_surface",
    "same_pdb_hotspot_strict": "adsorption_surface",
    "same_pdb_hotspot_relaxed": "adsorption_surface",
}

_NT_SUPERVISION_LOAD_LOGGED = False


def _canonical_neg_type(value: object) -> str:
    t = str(value or "unknown").strip()
    return _NEG_TYPE_MAP.get(t, t if t else "unknown")


# ---------------------------------------------------------------------------
# Raw graph loading
# ---------------------------------------------------------------------------

_STRUCT_PROXY_COLS = [
    "site_flatness_pca",
    "interface_distance_spread_norm",
    "min_contact_distance_angstrom",
    "mean_contact_distance_angstrom",
    "patch_node_count",
    "contact_density_per_nt",
]


def _load_raw_graph(graph_dir: Path, sample_id: str) -> dict:
    """Load and normalize a .pt graph file into a standard dict.

    Returns only the tensors needed for the protein tower — no dna_* tensors
    are returned here since they are supervision targets consumed by the loss.
    """
    g = torch.load(graph_dir / f"{sample_id}.pt", map_location="cpu", weights_only=False)
    x_lock = g.get("x_lock", g.get("x")).float()
    x_esm = g.get("x_esm", torch.zeros((x_lock.size(0), 0), dtype=torch.float32)).float()
    if x_esm.ndim == 1:
        x_esm = x_esm.unsqueeze(-1)
    pos = g.get("pos", torch.zeros((x_lock.size(0), 3), dtype=torch.float32)).float()
    edge_index = g.get("edge_index", None)
    if edge_index is None:
        n = x_lock.size(0)
        if n > 1:
            src = torch.arange(0, n - 1, dtype=torch.long)
            edge_index = torch.stack([torch.cat([src, src + 1]), torch.cat([src + 1, src])], 0)
        else:
            edge_index = torch.zeros((2, 0), dtype=torch.long)
    edge_attr = g.get("edge_attr", torch.zeros((edge_index.size(1), 45), dtype=torch.float32)).float()
    local_frames = g.get("local_frames", None)
    if local_frames is None:
        local_frames = torch.eye(3).unsqueeze(0).expand(x_lock.size(0), 3, 3).clone()
    return {
        "x_lock": x_lock,
        "x_esm": x_esm,
        "pos": pos,
        "edge_index": edge_index.long(),
        "edge_attr": edge_attr,
        "local_frames": local_frames.float(),
    }


# ---------------------------------------------------------------------------
# Dataset
# ---------------------------------------------------------------------------

class PretrainPairDataset(Dataset):
    """Contrastive pair dataset for pretrain.

    Sample mode: 'anchor' (default)
    - Each index corresponds to one anchor.
    - At __getitem__ time, one negative is sampled randomly from all available
      negatives for that anchor (dynamic per-epoch sampling).

    Sample mode: 'pair'
    - Each index corresponds to one (anchor, negative) pair directly.
    """

    def __init__(
        self,
        graph_dir: str | Path,
        pair_file: str | Path,
        metadata_path: str | Path,
        nt_supervision_path: Optional[str | Path] = None,
        sample_mode: str = "anchor",
        negatives_per_anchor_per_epoch: int = 1,
        max_pairs: int = 0,
        seed: int = 42,
        graph_cache_size: int = 4096,
        same_key_for_pos_neg: bool = True,
    ) -> None:
        self.graph_dir = Path(graph_dir)
        self.sample_mode = str(sample_mode).strip().lower()
        if self.sample_mode not in {"anchor", "pair"}:
            raise ValueError(f"sample_mode must be 'anchor' or 'pair', got {self.sample_mode!r}")
        self.negatives_per_anchor = int(max(1, negatives_per_anchor_per_epoch))
        self.same_key_for_pos_neg = bool(same_key_for_pos_neg)
        self.graph_cache_size = int(max(0, graph_cache_size))
        self._cache: Dict[str, dict] = {}
        self._cache_order: List[str] = []
        self.augment: bool = False
        self.training_phase: bool = True
        self._fold_cache: Dict[str, List[float]] = {}
        self._pair_difficulty: np.ndarray = np.ones((0,), dtype=np.float32)

        # --- Load pair table ---
        df_pairs = pd.read_parquet(pair_file).copy()
        df_pairs = self._normalize_pair_table(df_pairs)
        if max_pairs > 0 and len(df_pairs) > max_pairs:
            df_pairs = df_pairs.sample(n=max_pairs, random_state=seed).reset_index(drop=True)

        # Filter to pairs where both graphs exist
        graph_ids = {p.stem for p in self.graph_dir.glob("*.pt")}
        keep = (
            df_pairs["anchor_sample_id"].astype(str).isin(graph_ids) &
            df_pairs["negative_sample_id"].astype(str).isin(graph_ids)
        )
        n_dropped = int((~keep).sum())
        if n_dropped > 0:
            print(f"[PretrainDataset] Dropped {n_dropped} pairs with missing graphs.")
        df_pairs = df_pairs[keep].reset_index(drop=True)
        if df_pairs.empty:
            raise RuntimeError("No valid anchor-negative pairs after filtering for existing graphs.")

        self._df_pair_rows = df_pairs
        self._pair_difficulty = np.ones((len(self._df_pair_rows),), dtype=np.float32)

        # --- Load metadata ---
        self._meta_map: Dict[str, str] = {}       # sample_id → dna_sequence
        self._aff_map: Dict[str, float] = {}       # sample_id → affinity proxy
        self._struct_map: Dict[str, np.ndarray] = {}  # sample_id → struct proxy vector
        self._struct_dim: int = 0

        if Path(metadata_path).exists():
            df_meta = pd.read_parquet(metadata_path)
            sid = df_meta["sample_id"].astype(str).tolist() if "sample_id" in df_meta.columns else []
            if "dna_sequence" in df_meta.columns:
                self._meta_map = dict(zip(sid, df_meta["dna_sequence"].astype(str).tolist()))
            if "sample_id" in df_meta.columns:
                self._aff_map = self._compute_aff_proxy(df_meta)
                self._struct_map, self._struct_dim = self._compute_struct_proxy(df_meta)

        # --- NT supervision ---
        self._nt_map: Dict[str, np.ndarray] = {}  # sample_id → float32 array
        if nt_supervision_path and Path(nt_supervision_path).exists():
            df_nt = pd.read_parquet(nt_supervision_path)
            for _, r in df_nt.iterrows():
                sid_ = str(r.get("sample_id", ""))
                seq = self._meta_map.get(sid_, "")
                arr = normalize_nt_supervision_array(r.get("nt_contact_score"), len(seq))
                if arr.size > 0:
                    self._nt_map[sid_] = arr
            global _NT_SUPERVISION_LOAD_LOGGED
            if not _NT_SUPERVISION_LOAD_LOGGED:
                print(f"[PretrainDataset] nt_supervision loaded: {len(self._nt_map)} samples")
                _NT_SUPERVISION_LOAD_LOGGED = True

        # --- Build anchor index for 'anchor' mode ---
        if self.sample_mode == "anchor":
            self._anchor_pair_indices: Dict[str, List[int]] = {}
            self._anchor_best_pair: Dict[str, int] = {}
            anchor_rows = []
            for anchor_id, grp in df_pairs.groupby("anchor_sample_id", sort=False):
                idxs = grp.index.tolist()
                self._anchor_pair_indices[str(anchor_id)] = idxs
                best = int(grp["negative_binding_score"].astype(float).fillna(0.0).idxmax())
                self._anchor_best_pair[str(anchor_id)] = best
                rep = grp.iloc[0].copy()
                rep["num_negatives"] = len(idxs)
                if (grp["hard_negative_type"] == "other_dna_site").any():
                    rep["hard_negative_type"] = "other_dna_site"
                elif (grp["hard_negative_type"] == "adsorption_surface").any():
                    rep["hard_negative_type"] = "adsorption_surface"
                anchor_rows.append(rep)
            self._df_anchors = pd.DataFrame(anchor_rows).reset_index(drop=True)
        else:
            self._df_anchors = self._df_pair_rows.copy()

    # ------------------------------------------------------------------
    # Internal helpers
    # ------------------------------------------------------------------

    @staticmethod
    def _normalize_pair_table(df: pd.DataFrame) -> pd.DataFrame:
        """Unify old and new negative pair table schemas."""
        if {"anchor_sample_id", "negative_sample_id"}.issubset(df.columns):
            out = df.copy()
            if "hard_negative_type" in out.columns:
                out["hard_negative_type"] = out["hard_negative_type"].map(_canonical_neg_type)
            else:
                out["hard_negative_type"] = "unknown"
            if "negative_binding_score" not in out.columns:
                out["negative_binding_score"] = 0.5
            return out
        # Old format: sample_id + negative_sample_ids (list)
        if {"sample_id", "negative_sample_ids"}.issubset(df.columns):
            rows = []
            for _, row in df.iterrows():
                aid = str(row["sample_id"])
                neg_ids = list(row.get("negative_sample_ids") or [])
                scores = list(row.get("negative_binding_scores") or [])
                for i, nid in enumerate(neg_ids):
                    rows.append({
                        "anchor_sample_id": aid,
                        "negative_sample_id": str(nid),
                        "negative_binding_score": float(scores[i]) if i < len(scores) else 0.5,
                        "hard_negative_type": "adsorption_surface" if "BH" in str(nid) else "other_dna_site",
                        "pair_key_sequence": row.get("dna_sequence", ""),
                        "pdb_id": row.get("pdb_id", ""),
                    })
            return pd.DataFrame(rows) if rows else pd.DataFrame(
                columns=["anchor_sample_id", "negative_sample_id", "negative_binding_score",
                         "hard_negative_type", "pair_key_sequence", "pdb_id"]
            )
        raise RuntimeError("Pair file schema not recognized.")

    @staticmethod
    def _compute_aff_proxy(df: pd.DataFrame) -> Dict[str, float]:
        sid = df["sample_id"].astype(str).tolist()
        c = pd.to_numeric(df.get("num_contacts", 0), errors="coerce").fillna(0.0).clip(0.0)
        i = pd.to_numeric(df.get("interface_residue_count", 0), errors="coerce").fillna(0.0).clip(0.0)
        d = pd.to_numeric(df.get("contact_density_per_nt", 0), errors="coerce").fillna(0.0).clip(0.0)
        c_log = np.log1p(c.to_numpy(float))
        i_log = np.log1p(i.to_numpy(float))
        d_raw = d.to_numpy(float)
        def _norm(arr):
            q = float(np.quantile(arr, 0.95)) if arr.size else 1.0
            return np.clip(arr / max(1e-6, q), 0.0, 1.0)
        aff = 0.45 * _norm(c_log) + 0.35 * _norm(i_log) + 0.20 * _norm(d_raw)
        return {k: float(v) for k, v in zip(sid, aff.tolist())}

    @staticmethod
    def _compute_struct_proxy(df: pd.DataFrame) -> tuple[Dict[str, np.ndarray], int]:
        sid = df["sample_id"].astype(str).tolist()
        cols = _STRUCT_PROXY_COLS
        for c in cols:
            if c not in df.columns:
                df = df.copy()
                df[c] = 0.0
        arr = df[cols].apply(pd.to_numeric, errors="coerce").fillna(0.0).to_numpy(np.float32)
        mu = arr.mean(0, keepdims=True)
        sd = np.where(arr.std(0, keepdims=True) < 1e-6, 1.0, arr.std(0, keepdims=True))
        arr_z = np.clip((arr - mu) / sd, -5.0, 5.0).astype(np.float32)
        return {k: arr_z[i] for i, k in enumerate(sid)}, int(arr_z.shape[1])

    def filter_by_anchor_ids(self, keep_anchors: set[str]) -> None:
        """Filters the dataset to only include specific anchors, maintaining internal consistency."""
        keep_mask = self._df_pair_rows["anchor_sample_id"].astype(str).isin(keep_anchors)
        self._df_pair_rows = self._df_pair_rows[keep_mask].reset_index(drop=True)
        if self._df_pair_rows.empty:
            raise RuntimeError("Dataset is empty after filtering by anchor ids.")
        self._pair_difficulty = np.ones((len(self._df_pair_rows),), dtype=np.float32)
            
        if self.sample_mode == "anchor":
            self._anchor_pair_indices = {}
            self._anchor_best_pair = {}
            anchor_rows = []
            for anchor_id, grp in self._df_pair_rows.groupby("anchor_sample_id", sort=False):
                idxs = grp.index.tolist()
                self._anchor_pair_indices[str(anchor_id)] = idxs
                best = int(grp["negative_binding_score"].astype(float).fillna(0.0).idxmax())
                self._anchor_best_pair[str(anchor_id)] = best
                rep = grp.iloc[0].copy()
                rep["num_negatives"] = len(idxs)
                if (grp["hard_negative_type"] == "other_dna_site").any():
                    rep["hard_negative_type"] = "other_dna_site"
                elif (grp["hard_negative_type"] == "adsorption_surface").any():
                    rep["hard_negative_type"] = "adsorption_surface"
                anchor_rows.append(rep)
            self._df_anchors = pd.DataFrame(anchor_rows).reset_index(drop=True)

    def _graph(self, sample_id: str) -> dict:
        sid = str(sample_id)
        if sid in self._cache:
            return self._cache[sid]
        g = _load_raw_graph(self.graph_dir, sid)
        if self.graph_cache_size > 0:
            self._cache[sid] = g
            self._cache_order.append(sid)
            if len(self._cache_order) > self.graph_cache_size:
                evict = self._cache_order.pop(0)
                self._cache.pop(evict, None)
        return g

    def _fold(self, seq: str) -> List[float]:
        if seq not in self._fold_cache:
            self._fold_cache[seq] = compute_folding_features(seq)
        return self._fold_cache[seq]

    def _get_pair_row(self, idx: int) -> pd.Series:
        if self.sample_mode != "anchor":
            return self._df_pair_rows.iloc[idx]
        anchor_row = self._df_anchors.iloc[idx % len(self._df_anchors)]
        anchor_id = str(anchor_row["anchor_sample_id"])
        pair_indices = self._anchor_pair_indices.get(anchor_id, [])
        if not pair_indices:
            return anchor_row
        if self.training_phase:
            weights = self._pair_difficulty[pair_indices]
            weight_sum = float(weights.sum())
            if weight_sum > 0:
                row_idx = int(np.random.choice(pair_indices, p=(weights / weight_sum)))
            else:
                row_idx = random.choice(pair_indices)
        else:
            row_idx = self._anchor_best_pair.get(anchor_id, pair_indices[0])
        return self._df_pair_rows.iloc[row_idx]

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

    # ------------------------------------------------------------------
    # Dataset interface
    # ------------------------------------------------------------------

    def __len__(self) -> int:
        if self.sample_mode == "anchor":
            return len(self._df_anchors) * self.negatives_per_anchor
        return len(self._df_pair_rows)

    def __getitem__(self, idx: int) -> dict:
        row = self._get_pair_row(idx)
        anchor_id = str(row["anchor_sample_id"])
        neg_id = str(row["negative_sample_id"])
        pair_key_seq = str(row.get("pair_key_sequence", "") or "")
        anchor_seq = pair_key_seq if pair_key_seq else self._meta_map.get(anchor_id, "")
        neg_seq = anchor_seq if self.same_key_for_pos_neg else self._meta_map.get(neg_id, "")

        if self.augment:
            has_nt = anchor_id in self._nt_map or neg_id in self._nt_map
            sub_prob = 0.0 if has_nt else 0.05
            anchor_seq = augment_dna_sequence(anchor_seq, p_sub=sub_prob, p_rc=0.0 if has_nt else 0.3,
                                               p_shuffle_window=0.0 if has_nt else 0.1)
            if not self.same_key_for_pos_neg:
                neg_seq = augment_dna_sequence(neg_seq, p_sub=sub_prob, p_rc=0.0 if has_nt else 0.3,
                                               p_shuffle_window=0.0 if has_nt else 0.1)
            else:
                neg_seq = anchor_seq

        zero_struct = np.zeros((self._struct_dim if self._struct_dim > 0 else 6,), dtype=np.float32)
        return {
            "pair_row_id": int(row.name),
            "anchor_id": anchor_id,
            "negative_id": neg_id,
            "anchor_graph": self._graph(anchor_id),
            "negative_graph": self._graph(neg_id),
            "anchor_seq": anchor_seq,
            "negative_seq": neg_seq,
            "anchor_fold": self._fold(anchor_seq),
            "negative_fold": self._fold(neg_seq),
            "anchor_aff_proxy": float(np.clip(self._aff_map.get(anchor_id, 0.5), 0.0, 1.0)),
            "negative_aff_proxy": float(np.clip(self._aff_map.get(neg_id, 0.5), 0.0, 1.0)),
            "anchor_struct_proxy": np.asarray(self._struct_map.get(anchor_id, zero_struct), np.float32),
            "negative_struct_proxy": np.asarray(self._struct_map.get(neg_id, zero_struct), np.float32),
            "anchor_nt_score": normalize_nt_supervision_array(self._nt_map.get(anchor_id), len(anchor_seq)),
            "negative_nt_score": normalize_nt_supervision_array(self._nt_map.get(neg_id), len(neg_seq)),
            "neg_bind_score": float(row.get("negative_binding_score", 0.5)),
            "hard_negative_type": str(row.get("hard_negative_type", "unknown")),
            "pdb_id": str(row.get("pdb_id", "")),
        }

    @property
    def df_pairs(self) -> pd.DataFrame:
        """The active pair/anchor dataframe (for sampler weight computation etc.)."""
        return self._df_anchors if self.sample_mode == "anchor" else self._df_pair_rows
