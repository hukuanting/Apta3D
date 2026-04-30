#!/usr/bin/env python
from __future__ import annotations

import argparse
import json
import math
import random
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import torch
import torch.nn as nn


DNA_COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def set_seed(seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)


def max_run(seq: str, allowed: set[str]) -> int:
    best = 0
    cur = 0
    for ch in seq:
        if ch in allowed:
            cur += 1
            best = max(best, cur)
        else:
            cur = 0
    return best


def fold_proxy_features(seq: str) -> np.ndarray:
    s = "".join(ch for ch in str(seq).upper() if ch in {"A", "C", "G", "T"})
    n = len(s)
    if n == 0:
        return np.zeros(8, dtype=np.float32)
    gc = (s.count("G") + s.count("C")) / n
    max_g = max_run(s, {"G"})
    max_gc = max_run(s, {"G", "C"})
    max_at = max_run(s, {"A", "T"})
    # lightweight self-complementarity proxy
    rc = "".join(DNA_COMP.get(ch, "N") for ch in reversed(s))
    m = 0
    for i in range(min(len(s), len(rc))):
        if s[i] == rc[i]:
            m += 1
    self_comp = m / max(1, n)
    g4_like = 1.0 if "GGG" in s and s.count("GGG") >= 2 else 0.0
    return np.asarray(
        [
            min(1.0, n / 120.0),
            gc,
            min(1.0, max_g / 8.0),
            min(1.0, max_gc / 12.0),
            min(1.0, max_at / 12.0),
            self_comp,
            g4_like,
            float(len(set(s)) / 4.0),
        ],
        dtype=np.float32,
    )


def summarize_graph(graph_path: Path, esm_cap: int) -> np.ndarray:
    g = torch.load(graph_path, map_location="cpu", weights_only=False)
    x_lock = g.get("x_lock", g.get("x"))
    if x_lock is None:
        raise RuntimeError(f"Graph missing x/x_lock: {graph_path}")
    x_lock = x_lock.float()
    x_esm = g.get("x_esm", torch.zeros((x_lock.size(0), 0), dtype=torch.float32)).float()
    if x_esm.ndim == 1:
        x_esm = x_esm.unsqueeze(-1)
    lock_mean = x_lock.mean(dim=0).numpy()
    lock_std = x_lock.std(dim=0, unbiased=False).numpy()
    esm_dim = int(x_esm.size(1))
    cap = min(max(0, int(esm_cap)), esm_dim)
    if cap > 0:
        esm_mean = x_esm[:, :cap].mean(dim=0).numpy()
    else:
        esm_mean = np.zeros((0,), dtype=np.float32)
    edge_index = g.get("edge_index", None)
    edge_count = int(edge_index.size(1)) if edge_index is not None else 0
    scalar = np.asarray([float(x_lock.size(0)), float(edge_count)], dtype=np.float32)
    return np.concatenate([lock_mean, lock_std, esm_mean, scalar]).astype(np.float32)


def auc_score(y_true: np.ndarray, y_score: np.ndarray) -> float:
    # rank-based AUC (Mann-Whitney U)
    y_true = y_true.astype(np.int32)
    pos = y_true == 1
    neg = y_true == 0
    n_pos = int(pos.sum())
    n_neg = int(neg.sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    order = np.argsort(y_score)
    ranks = np.empty_like(order, dtype=np.float64)
    ranks[order] = np.arange(1, len(y_score) + 1, dtype=np.float64)
    sum_pos = float(ranks[pos].sum())
    u = sum_pos - (n_pos * (n_pos + 1) / 2.0)
    return float(u / (n_pos * n_neg))


def build_pair_vector(
    anchor_id: str,
    negative_id: str,
    key_seq: str,
    meta_map: Dict[str, dict],
    graph_map: Dict[str, np.ndarray],
    meta_cols: List[str],
) -> np.ndarray:
    ar = meta_map[anchor_id]
    nr = meta_map[negative_id]
    meta_delta = []
    for c in meta_cols:
        av = float(ar.get(c, 0.0))
        nv = float(nr.get(c, 0.0))
        meta_delta.append(av - nv)
    g_delta = graph_map[anchor_id] - graph_map[negative_id]
    kf = fold_proxy_features(key_seq)
    return np.concatenate([np.asarray(meta_delta, dtype=np.float32), g_delta, kf]).astype(np.float32)


def train_logreg_probe(x_train: np.ndarray, y_train: np.ndarray, x_test: np.ndarray, y_test: np.ndarray) -> dict:
    xtr = torch.tensor(x_train, dtype=torch.float32)
    ytr = torch.tensor(y_train, dtype=torch.float32).view(-1, 1)
    xte = torch.tensor(x_test, dtype=torch.float32)
    yte = torch.tensor(y_test, dtype=torch.float32).view(-1, 1)
    model = nn.Linear(xtr.size(1), 1)
    opt = torch.optim.AdamW(model.parameters(), lr=5e-2, weight_decay=1e-2)
    loss_fn = nn.BCEWithLogitsLoss()
    best = None
    best_state = None
    bad = 0
    for epoch in range(1, 301):
        model.train()
        opt.zero_grad(set_to_none=True)
        loss = loss_fn(model(xtr), ytr)
        loss.backward()
        opt.step()
        with torch.no_grad():
            model.eval()
            te_logit = model(xte)
            te_loss = loss_fn(te_logit, yte).item()
        if best is None or te_loss < best - 1e-5:
            best = te_loss
            best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
            bad = 0
        else:
            bad += 1
        if bad >= 30:
            break
    if best_state is not None:
        model.load_state_dict(best_state, strict=True)
    with torch.no_grad():
        tr_prob = torch.sigmoid(model(xtr)).squeeze(-1).numpy()
        te_prob = torch.sigmoid(model(xte)).squeeze(-1).numpy()
    tr_pred = (tr_prob >= 0.5).astype(np.int32)
    te_pred = (te_prob >= 0.5).astype(np.int32)
    return {
        "train_acc": float((tr_pred == y_train).mean()),
        "test_acc": float((te_pred == y_test).mean()),
        "train_auc": float(auc_score(y_train, tr_prob)),
        "test_auc": float(auc_score(y_test, te_prob)),
        "test_loss_best": float(best if best is not None else math.nan),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Validate whether v2 model inputs have learnable directional signal.")
    ap.add_argument("--dataset_root", required=True)
    ap.add_argument("--pair_file", required=True)
    ap.add_argument("--max_pairs", type=int, default=80)
    ap.add_argument("--esm_cap", type=int, default=16)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--output_json", default="")
    args = ap.parse_args()

    set_seed(args.seed)
    root = Path(args.dataset_root)
    pair_path = Path(args.pair_file)
    meta_path = root / "metadata.parquet"
    graph_dir = root / "graphs"
    if not meta_path.exists() or not pair_path.exists() or not graph_dir.exists():
        raise FileNotFoundError("Missing dataset_root metadata/graphs or pair_file.")

    df_meta = pd.read_parquet(meta_path)
    df_pairs = pd.read_parquet(pair_path)
    if args.max_pairs > 0 and len(df_pairs) > args.max_pairs:
        df_pairs = df_pairs.sample(n=args.max_pairs, random_state=args.seed).reset_index(drop=True)

    df_meta["sample_id"] = df_meta["sample_id"].astype(str)
    meta_map = {str(r["sample_id"]): r.to_dict() for _, r in df_meta.iterrows()}
    required_ids = sorted(
        set(df_pairs["anchor_sample_id"].astype(str).tolist())
        | set(df_pairs["negative_sample_id"].astype(str).tolist())
    )

    graph_map: Dict[str, np.ndarray] = {}
    missing_graph = 0
    for sid in required_ids:
        gp = graph_dir / f"{sid}.pt"
        if not gp.exists():
            missing_graph += 1
            continue
        graph_map[sid] = summarize_graph(gp, esm_cap=args.esm_cap)

    df_pairs = df_pairs[
        df_pairs["anchor_sample_id"].astype(str).isin(graph_map.keys())
        & df_pairs["negative_sample_id"].astype(str).isin(graph_map.keys())
    ].reset_index(drop=True)
    if len(df_pairs) < 20:
        raise RuntimeError(f"Too few valid pairs after filtering: {len(df_pairs)}")

    same_key_ratio = float(
        (
            df_pairs.get("pair_key_sequence", df_pairs["anchor_sample_id"])
            .astype(str)
            .str.len()
            > 0
        ).mean()
    )
    if "pair_key_sample_id" in df_pairs.columns:
        # Strict same-key contract check:
        same_key_contract = float(
            (df_pairs["pair_key_sample_id"].astype(str) == df_pairs["anchor_sample_id"].astype(str)).mean()
        )
    else:
        same_key_contract = 0.0

    meta_cols = [
        "num_contacts",
        "interface_residue_count",
        "contact_density_per_nt",
        "pos_residue_fraction",
        "neg_residue_fraction",
        "aromatic_residue_fraction",
        "polar_residue_fraction",
        "min_contact_distance_angstrom",
        "mean_contact_distance_angstrom",
        "patch_node_count",
        "gc_content",
        "g_tract_count",
        "dna_length",
    ]
    meta_cols = [c for c in meta_cols if c in df_meta.columns]

    # Group split by pdb_id to reduce leakage.
    groups = sorted(df_pairs["pdb_id"].astype(str).unique().tolist())
    random.Random(args.seed).shuffle(groups)
    n_val = max(1, int(round(len(groups) * 0.2)))
    val_groups = set(groups[:n_val])
    train_pairs = df_pairs[~df_pairs["pdb_id"].astype(str).isin(val_groups)].reset_index(drop=True)
    test_pairs = df_pairs[df_pairs["pdb_id"].astype(str).isin(val_groups)].reset_index(drop=True)
    if len(train_pairs) < 8 or len(test_pairs) < 4:
        # fallback random split
        df_pairs = df_pairs.sample(frac=1.0, random_state=args.seed).reset_index(drop=True)
        cut = max(1, int(0.8 * len(df_pairs)))
        train_pairs = df_pairs.iloc[:cut].reset_index(drop=True)
        test_pairs = df_pairs.iloc[cut:].reset_index(drop=True)

    def make_xy(df: pd.DataFrame) -> Tuple[np.ndarray, np.ndarray]:
        x_rows = []
        y_rows = []
        for _, r in df.iterrows():
            a = str(r["anchor_sample_id"])
            n = str(r["negative_sample_id"])
            key = str(r.get("pair_key_sequence", "")) or str(meta_map[a].get("dna_sequence", ""))
            x_pos = build_pair_vector(a, n, key, meta_map, graph_map, meta_cols)
            x_neg = build_pair_vector(n, a, key, meta_map, graph_map, meta_cols)
            x_rows.append(x_pos)
            y_rows.append(1)
            x_rows.append(x_neg)
            y_rows.append(0)
        return np.asarray(x_rows, dtype=np.float32), np.asarray(y_rows, dtype=np.int32)

    x_train, y_train = make_xy(train_pairs)
    x_test, y_test = make_xy(test_pairs)
    mu = x_train.mean(axis=0, keepdims=True)
    sd = x_train.std(axis=0, keepdims=True)
    sd[sd < 1e-6] = 1.0
    x_train = (x_train - mu) / sd
    x_test = (x_test - mu) / sd

    probe = train_logreg_probe(x_train, y_train, x_test, y_test)

    # Feature-level directional sanity from original orientation.
    direction_stats = {}
    for c in ["num_contacts", "interface_residue_count", "contact_density_per_nt", "pos_residue_fraction"]:
        if c not in meta_cols:
            continue
        vals = []
        for _, r in df_pairs.iterrows():
            a = str(r["anchor_sample_id"])
            n = str(r["negative_sample_id"])
            vals.append(float(meta_map[a].get(c, 0.0)) - float(meta_map[n].get(c, 0.0)))
        arr = np.asarray(vals, dtype=np.float32)
        direction_stats[c] = {
            "mean_delta": float(arr.mean()),
            "positive_fraction": float((arr > 0).mean()),
        }

    out = {
        "input": {
            "dataset_root": str(root),
            "pair_file": str(pair_path),
            "max_pairs": int(args.max_pairs),
            "seed": int(args.seed),
        },
        "data_integrity": {
            "pairs_used": int(len(df_pairs)),
            "train_pairs": int(len(train_pairs)),
            "test_pairs": int(len(test_pairs)),
            "unique_ids_used": int(len(required_ids)),
            "missing_graph_ids": int(missing_graph),
            "same_key_sequence_nonempty_ratio": float(same_key_ratio),
            "same_key_contract_ratio": float(same_key_contract),
            "feature_dim": int(x_train.shape[1]),
        },
        "directional_sanity": direction_stats,
        "learnability_probe": probe,
        "verdict": {
            "learnable_signal_present": bool(probe["test_acc"] >= 0.65 and probe["test_auc"] >= 0.70),
            "criterion": "test_acc>=0.65 and test_auc>=0.70",
        },
    }

    text = json.dumps(out, indent=2)
    print(text)
    if args.output_json:
        Path(args.output_json).write_text(text, encoding="utf-8")


if __name__ == "__main__":
    main()

