#!/usr/bin/env python
from __future__ import annotations

import argparse
import json
import os
import random
import shutil
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Tuple

import pandas as pd


def _ts() -> str:
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def _log(msg: str) -> None:
    print(f"[{_ts()}] {msg}", flush=True)


def _make_group_splits(df: pd.DataFrame, seed: int, val_ratio: float, test_ratio: float) -> Tuple[List[str], List[str], List[str]]:
    groups = sorted(df["pdb_id"].astype(str).unique().tolist())
    rng = random.Random(seed)
    rng.shuffle(groups)
    n = len(groups)
    n_test = max(1, int(round(n * test_ratio)))
    n_val = max(1, int(round(n * val_ratio)))
    if n_test + n_val >= n:
        n_test = max(1, n // 10)
        n_val = max(1, n // 10)
    test_g = set(groups[:n_test])
    val_g = set(groups[n_test : n_test + n_val])
    train_g = set(groups) - test_g - val_g
    if not train_g:
        train_g = set(groups) - test_g

    train_ids = sorted(df[df["pdb_id"].astype(str).isin(train_g)]["sample_id"].astype(str).tolist())
    val_ids = sorted(df[df["pdb_id"].astype(str).isin(val_g)]["sample_id"].astype(str).tolist())
    test_ids = sorted(df[df["pdb_id"].astype(str).isin(test_g)]["sample_id"].astype(str).tolist())
    return train_ids, val_ids, test_ids


def _safe_hardlink_or_copy(src: Path, dst: Path, use_hardlink: bool) -> str:
    if dst.exists():
        return "exists"
    dst.parent.mkdir(parents=True, exist_ok=True)
    if use_hardlink:
        try:
            os.link(src, dst)
            return "hardlink"
        except Exception:
            pass
    shutil.copy2(src, dst)
    return "copy"


def main() -> None:
    ap = argparse.ArgumentParser(description="Clean pretrain_v2 dataset with quality filters and per-chain top-k sites.")
    ap.add_argument("--input_dir", default="data/pretrain_v2/gold_v2_final")
    ap.add_argument("--output_dir", default="data/pretrain_v2/gold_v2_final_clean")
    ap.add_argument("--min_contacts", type=int, default=4)
    ap.add_argument("--min_interface_residues", type=int, default=3)
    ap.add_argument("--min_contact_density", type=float, default=0.12)
    ap.add_argument("--min_dna_len", type=int, default=8)
    ap.add_argument("--max_dna_len", type=int, default=256)
    ap.add_argument("--max_sites_per_dna_chain", type=int, default=2)
    ap.add_argument("--val_ratio", type=float, default=0.1)
    ap.add_argument("--test_ratio", type=float, default=0.1)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--use_hardlink", action="store_true")
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()

    in_dir = Path(args.input_dir).resolve()
    out_dir = Path(args.output_dir).resolve()
    in_meta = in_dir / "metadata.parquet"
    in_contacts = in_dir / "contacts.parquet"
    in_graphs = in_dir / "graphs"
    out_graphs = out_dir / "graphs"
    out_splits = out_dir / "splits"

    if not in_meta.exists() or not in_contacts.exists() or not in_graphs.exists():
        raise FileNotFoundError(f"Missing required files under {in_dir}")

    out_dir.mkdir(parents=True, exist_ok=True)
    out_graphs.mkdir(parents=True, exist_ok=True)
    out_splits.mkdir(parents=True, exist_ok=True)

    _log(f"[LOAD] metadata={in_meta}")
    df_meta = pd.read_parquet(in_meta).copy()
    _log(f"[LOAD] contacts={in_contacts}")
    df_contacts = pd.read_parquet(in_contacts).copy()

    required_cols = [
        "sample_id",
        "pdb_id",
        "dna_chain",
        "num_contacts",
        "interface_residue_count",
        "contact_density_per_nt",
        "dna_length",
    ]
    miss = [c for c in required_cols if c not in df_meta.columns]
    if miss:
        raise RuntimeError(f"metadata missing required columns: {miss}")

    total_rows = int(len(df_meta))
    _log(f"[STATS] total_samples={total_rows}")

    # Build filter mask.
    mask_contacts = pd.to_numeric(df_meta["num_contacts"], errors="coerce") >= int(args.min_contacts)
    mask_iface = pd.to_numeric(df_meta["interface_residue_count"], errors="coerce") >= int(args.min_interface_residues)
    mask_density = pd.to_numeric(df_meta["contact_density_per_nt"], errors="coerce") >= float(args.min_contact_density)
    dna_len = pd.to_numeric(df_meta["dna_length"], errors="coerce")
    mask_dna_len = (dna_len >= int(args.min_dna_len)) & (dna_len <= int(args.max_dna_len))
    base_mask = mask_contacts & mask_iface & mask_density & mask_dna_len

    df_keep = df_meta[base_mask].copy()
    _log(f"[FILTER] keep_after_quality={len(df_keep)} ({len(df_keep)/max(1,total_rows):.4f})")

    # Keep top-k sites per (pdb_id, dna_chain) by contact evidence.
    df_keep = df_keep.sort_values(
        by=["pdb_id", "dna_chain", "num_contacts", "interface_residue_count", "contact_density_per_nt"],
        ascending=[True, True, False, False, False],
    )
    if int(args.max_sites_per_dna_chain) > 0:
        df_keep = df_keep.groupby(["pdb_id", "dna_chain"], as_index=False).head(int(args.max_sites_per_dna_chain))
    df_keep = df_keep.drop_duplicates(subset=["sample_id"]).reset_index(drop=True)
    _log(f"[FILTER] keep_after_topk={len(df_keep)} ({len(df_keep)/max(1,total_rows):.4f})")

    # Keep only samples with existing graph artifacts.
    graph_exists = df_keep["sample_id"].astype(str).apply(lambda sid: (in_graphs / f"{sid}.pt").exists())
    missing_graph_df = df_keep[~graph_exists][["sample_id", "pdb_id", "dna_chain"]].copy()
    if not missing_graph_df.empty:
        missing_graph_df["reason"] = "missing_graph"
    df_keep = df_keep[graph_exists].copy().reset_index(drop=True)
    keep_ids = set(df_keep["sample_id"].astype(str).tolist())
    _log(f"[FILTER] keep_after_graph_check={len(df_keep)}")

    # Subset contacts.
    df_contacts_keep = df_contacts[df_contacts["sample_id"].astype(str).isin(keep_ids)].copy()
    _log(f"[FILTER] contacts_kept={len(df_contacts_keep)}")

    # Copy or hardlink graph files.
    mode_count = {"hardlink": 0, "copy": 0, "exists": 0, "missing": 0}
    for sid in df_keep["sample_id"].astype(str):
        src = in_graphs / f"{sid}.pt"
        dst = out_graphs / f"{sid}.pt"
        if not src.exists():
            mode_count["missing"] += 1
            continue
        if args.resume and dst.exists():
            mode_count["exists"] += 1
            continue
        mode = _safe_hardlink_or_copy(src, dst, use_hardlink=bool(args.use_hardlink))
        mode_count[mode] = mode_count.get(mode, 0) + 1
    _log(f"[GRAPH] hardlink={mode_count.get('hardlink',0)} copy={mode_count.get('copy',0)} exists={mode_count.get('exists',0)} missing={mode_count.get('missing',0)}")

    # Write outputs.
    out_meta = out_dir / "metadata.parquet"
    out_contacts = out_dir / "contacts.parquet"
    out_report = out_dir / "processing_report.json"
    out_errors = out_dir / "errors.csv"
    df_keep.to_parquet(out_meta, index=False)
    df_contacts_keep.to_parquet(out_contacts, index=False)

    # Rebuild splits by pdb_id.
    tr, va, te = _make_group_splits(df_keep, seed=int(args.seed), val_ratio=float(args.val_ratio), test_ratio=float(args.test_ratio))
    (out_splits / "train.txt").write_text("\n".join(tr) + ("\n" if tr else ""), encoding="utf-8")
    (out_splits / "val.txt").write_text("\n".join(va) + ("\n" if va else ""), encoding="utf-8")
    (out_splits / "test.txt").write_text("\n".join(te) + ("\n" if te else ""), encoding="utf-8")

    # Audit dropped samples.
    reason_df = df_meta[["sample_id", "pdb_id", "dna_chain"]].copy()
    reason_df["reason"] = ""
    reason_df.loc[~mask_contacts, "reason"] = reason_df.loc[~mask_contacts, "reason"] + "|low_contacts"
    reason_df.loc[~mask_iface, "reason"] = reason_df.loc[~mask_iface, "reason"] + "|small_interface"
    reason_df.loc[~mask_density, "reason"] = reason_df.loc[~mask_density, "reason"] + "|low_contact_density"
    reason_df.loc[~mask_dna_len, "reason"] = reason_df.loc[~mask_dna_len, "reason"] + "|dna_len_out_of_range"
    keep_after_quality = set(df_meta.loc[base_mask, "sample_id"].astype(str).tolist())
    keep_after_topk = set(df_keep["sample_id"].astype(str).tolist())
    reason_df.loc[
        reason_df["sample_id"].astype(str).isin(keep_after_quality) & (~reason_df["sample_id"].astype(str).isin(keep_after_topk)),
        "reason",
    ] = reason_df.loc[
        reason_df["sample_id"].astype(str).isin(keep_after_quality) & (~reason_df["sample_id"].astype(str).isin(keep_after_topk)),
        "reason",
    ] + "|topk_pruned_or_missing_graph"
    if not missing_graph_df.empty:
        reason_df = pd.concat([reason_df, missing_graph_df], axis=0, ignore_index=True)
    reason_df = reason_df[reason_df["reason"].str.len() > 0].copy()
    reason_df["reason"] = reason_df["reason"].str.strip("|")
    if not reason_df.empty:
        reason_df.to_csv(out_errors, index=False, encoding="utf-8")

    rep: Dict[str, float | int] = {
        "input_sample_count": int(total_rows),
        "output_sample_count": int(len(df_keep)),
        "output_contact_count": int(len(df_contacts_keep)),
        "output_pdb_count": int(df_keep["pdb_id"].astype(str).nunique()),
        "output_dna_chain_pairs": int(df_keep.groupby(["pdb_id", "dna_chain"]).ngroups),
        "quality_keep_ratio": float(len(df_meta[base_mask]) / max(1, total_rows)),
        "final_keep_ratio": float(len(df_keep) / max(1, total_rows)),
        "min_contacts": int(args.min_contacts),
        "min_interface_residues": int(args.min_interface_residues),
        "min_contact_density": float(args.min_contact_density),
        "dna_len_range": [int(args.min_dna_len), int(args.max_dna_len)],
        "max_sites_per_dna_chain": int(args.max_sites_per_dna_chain),
        "train_count": int(len(tr)),
        "val_count": int(len(va)),
        "test_count": int(len(te)),
    }
    out_report.write_text(json.dumps(rep, indent=2), encoding="utf-8")

    _log(f"[DONE] output_dir={out_dir}")
    _log(f"[DONE] output_sample_count={len(df_keep)}")


if __name__ == "__main__":
    main()
