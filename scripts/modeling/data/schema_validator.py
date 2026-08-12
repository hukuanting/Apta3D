"""
schema_validator.py
===================
Pre-training data integrity checks.

Validates:
1. Required parquet columns exist.
2. All graph files referenced in metadata/negatives actually exist on disk.
3. Negative pairs do not cross PDB boundaries (finetune-specific rule).
4. Broken/unreadable graph files are detected and reported.

All checks emit warnings/errors via print() — no exceptions unless
a dataset is completely unusable, in which case RuntimeError is raised.
"""
from __future__ import annotations
from pathlib import Path
from typing import List, Optional, Set

import pandas as pd
import torch


# ---------------------------------------------------------------------------
# Required column sets (minimum contract)
# ---------------------------------------------------------------------------

_PRETRAIN_METADATA_COLS = {
    "sample_id", "pdb_id", "dna_sequence",
}
_PRETRAIN_NEGATIVE_COLS = {
    "anchor_sample_id", "negative_sample_id",
}
_FINETUNE_METADATA_COLS = {
    "sample_id", "parent_record_id", "branch", "graph_path",
    "aptamer_sequence_model", "has_kd_supervision",
    "enable_sequence_loss", "structure_loss_weight",
    "has_contrastive_supervision",
}
_FINETUNE_NEGATIVE_COLS = {
    "anchor_sample_id", "negative_sample_id", "pair_key_sequence",
    "hard_negative_type",
}
_FINETUNE_NEG_SAMPLE_COLS = {
    "sample_id", "graph_path",
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _check_columns(df: pd.DataFrame, required: Set[str], label: str) -> List[str]:
    missing = sorted(required - set(df.columns))
    if missing:
        print(f"[VALIDATE][WARN] {label}: missing columns {missing}")
    return missing


def _check_graph_files(
    graph_dir: Path,
    sample_ids: List[str],
    label: str,
    max_broken_check: int = 200,
) -> tuple[int, int]:
    """Check that .pt files exist for all sample_ids.

    Returns (found_count, missing_count).
    For a random sample up to max_broken_check, also tries torch.load to detect
    corrupt files.
    """
    missing = []
    found = []
    for sid in sample_ids:
        p = graph_dir / f"{sid}.pt"
        if p.exists():
            found.append(sid)
        else:
            missing.append(sid)

    if missing:
        print(
            f"[VALIDATE][WARN] {label}: {len(missing)}/{len(sample_ids)} "
            f"graph files missing. First 5: {missing[:5]}"
        )
    else:
        print(f"[VALIDATE][OK] {label}: all {len(sample_ids)} graph files present.")

    # Spot-check for corrupt files
    import random as _random
    check_sample = found[: min(max_broken_check, len(found))]
    if len(check_sample) > max_broken_check:
        check_sample = _random.sample(found, max_broken_check)
    broken = []
    for sid in check_sample:
        try:
            torch.load(graph_dir / f"{sid}.pt", map_location="cpu", weights_only=False)
        except Exception as e:
            broken.append((sid, str(e)))
    if broken:
        print(
            f"[VALIDATE][WARN] {label}: {len(broken)} broken graph files "
            f"detected in spot-check. First: {broken[0]}"
        )
    else:
        print(f"[VALIDATE][OK] {label}: spot-check of {len(check_sample)} files OK.")

    return len(found), len(missing)


def _check_no_cross_pdb_negatives(
    pair_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    label: str,
) -> int:
    """Verify that no negative pair crosses PDB boundaries.

    Returns number of violations found.
    """
    if "pdb_id" not in meta_df.columns:
        print(f"[VALIDATE][SKIP] {label}: no pdb_id in metadata, skipping cross-PDB check.")
        return 0
    sid_to_pdb = meta_df.set_index("sample_id")["pdb_id"].astype(str).to_dict()
    violations = 0
    for _, row in pair_df.iterrows():
        a_pdb = sid_to_pdb.get(str(row.get("anchor_sample_id", "")), "")
        n_pdb = sid_to_pdb.get(str(row.get("negative_sample_id", "")), "")
        if a_pdb and n_pdb and a_pdb != n_pdb:
            violations += 1
    if violations > 0:
        print(
            f"[VALIDATE][ERROR] {label}: {violations} cross-PDB negative pairs found. "
            "This violates the training contract."
        )
    else:
        print(f"[VALIDATE][OK] {label}: no cross-PDB negatives detected.")
    return violations


def _check_finetune_split_contract(df_meta: pd.DataFrame, summary: dict) -> None:
    """Audit biological split metadata used by FinetuneRunner.

    The runner splits by split_group, so missing or collapsed split groups make
    validation vulnerable to target/family leakage.
    """
    if "split_group" not in df_meta.columns:
        print("[VALIDATE][WARN] finetune/metadata: missing split_group; group-aware validation cannot be audited.")
        summary["warnings"] += 1
        return

    split_group = df_meta["split_group"].astype(str).str.strip()
    empty_count = int((split_group == "").sum())
    unique_count = int(split_group[split_group != ""].nunique())
    summary["split_group_unique"] = unique_count
    summary["split_group_empty"] = empty_count
    if empty_count > 0:
        print(f"[VALIDATE][WARN] finetune/metadata: {empty_count} rows have empty split_group.")
        summary["warnings"] += 1
    if unique_count < 2:
        print(
            "[VALIDATE][WARN] finetune/metadata: fewer than 2 non-empty split groups; "
            "validation cannot measure held-out target generalization."
        )
        summary["warnings"] += 1
    else:
        print(f"[VALIDATE][OK] finetune/metadata: split_group unique={unique_count}.")

    split_cols = [c for c in ("split", "split_name", "dataset_split") if c in df_meta.columns]
    has_test = False
    for col in split_cols:
        vals = set(df_meta[col].astype(str).str.lower())
        has_test = has_test or ("test" in vals)
    summary["has_explicit_test_split"] = bool(has_test)
    if not has_test:
        print(
            "[VALIDATE][WARN] finetune/metadata: no explicit held-out test split detected. "
            "Train/validation may be sufficient for development, but not publication-level claims."
        )
        summary["warnings"] += 1


def _check_finetune_pair_contract(
    df_pairs: pd.DataFrame,
    df_meta: pd.DataFrame,
    df_neg: pd.DataFrame,
    summary: dict,
) -> None:
    """Audit pair and hard-negative integrity for specificity training."""
    if len(df_pairs) == 0:
        print("[VALIDATE][WARN] finetune/pairs: no hard-negative pairs available.")
        summary["warnings"] += 1
        return

    meta_sids = set(df_meta["sample_id"].astype(str)) if "sample_id" in df_meta.columns else set()
    neg_sids = set(df_neg["sample_id"].astype(str)) if "sample_id" in df_neg.columns else set()
    pair_anchors = set(df_pairs["anchor_sample_id"].astype(str))
    pair_negs = set(df_pairs["negative_sample_id"].astype(str))

    dangling_anchors = pair_anchors - meta_sids
    if dangling_anchors:
        print(f"[VALIDATE][WARN] finetune/pairs: {len(dangling_anchors)} anchors not in metadata. Examples: {list(dangling_anchors)[:5]}")
        summary["warnings"] += 1
    else:
        print(f"[VALIDATE][OK] finetune/pairs: all {len(pair_anchors)} anchors resolve to metadata.")

    unresolved_negs = pair_negs - meta_sids - neg_sids
    if unresolved_negs:
        print(f"[VALIDATE][WARN] finetune/pairs: {len(unresolved_negs)} negatives unresolved. Examples: {list(unresolved_negs)[:5]}")
        summary["warnings"] += 1
    else:
        print(f"[VALIDATE][OK] finetune/pairs: all {len(pair_negs)} negatives resolve to metadata or negative_samples.")

    if "pair_key_sequence" in df_pairs.columns:
        empty_key = int((df_pairs["pair_key_sequence"].astype(str).str.strip() == "").sum())
        summary["empty_pair_key_sequence"] = empty_key
        if empty_key > 0:
            print(f"[VALIDATE][WARN] finetune/pairs: {empty_key} rows have empty pair_key_sequence.")
            summary["warnings"] += 1

    if "hard_negative_type" in df_pairs.columns:
        type_counts = df_pairs["hard_negative_type"].astype(str).value_counts().to_dict()
        summary["hard_negative_type_counts"] = type_counts
        print(f"[VALIDATE][INFO] hard_negative_type_counts={type_counts}")
        if type_counts.get("same_pdb_other_dna_site", 0) == 0:
            print(
                "[VALIDATE][WARN] finetune/pairs: no same_pdb_other_dna_site negatives. "
                "Specificity training may over-rely on easy adsorption/off-target surfaces."
            )
            summary["warnings"] += 1

    if {"anchor_sample_id", "negative_sample_id"}.issubset(df_pairs.columns):
        self_pairs = int((df_pairs["anchor_sample_id"].astype(str) == df_pairs["negative_sample_id"].astype(str)).sum())
        summary["self_negative_pairs"] = self_pairs
        if self_pairs > 0:
            print(f"[VALIDATE][WARN] finetune/pairs: {self_pairs} rows use the anchor itself as negative.")
            summary["warnings"] += 1

    if {"hard_negative_type", "anchor_site_id", "negative_site_id"}.issubset(df_pairs.columns):
        same_type = df_pairs["hard_negative_type"].astype(str) == "same_pdb_other_dna_site"
        same_site = df_pairs["anchor_site_id"].astype(str) == df_pairs["negative_site_id"].astype(str)
        contradictory = int((same_type & same_site).sum())
        summary["same_site_negative_conflicts"] = contradictory
        if contradictory > 0:
            print(
                f"[VALIDATE][WARN] finetune/pairs: {contradictory} same-site negatives have identical "
                "anchor_site_id and negative_site_id."
            )
            summary["warnings"] += 1


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def validate_pretrain_data(
    graph_dir: str | Path,
    metadata_path: str | Path,
    pair_file: str | Path,
    nt_supervision_path: Optional[str | Path] = None,
    max_broken_check: int = 200,
    raise_on_empty: bool = True,
) -> dict:
    """Run all pretrain data integrity checks.

    Returns a summary dict with counts of issues found.
    Raises RuntimeError if the dataset is completely unusable.
    """
    graph_dir = Path(graph_dir)
    metadata_path = Path(metadata_path)
    pair_file = Path(pair_file)

    print("[VALIDATE] === Pretrain Data Integrity Check ===")
    summary: dict = {"errors": 0, "warnings": 0}

    # 1. Paths exist
    for p, label in [(graph_dir, "graph_dir"), (metadata_path, "metadata"), (pair_file, "pair_file")]:
        if not p.exists():
            print(f"[VALIDATE][ERROR] {label} not found: {p}")
            summary["errors"] += 1
    if summary["errors"] > 0:
        raise RuntimeError(f"Pretrain data paths missing. See logs above.")

    # 2. Load and check schemas
    df_meta = pd.read_parquet(metadata_path)
    df_pairs = pd.read_parquet(pair_file)
    print(f"[VALIDATE] metadata rows={len(df_meta)} pair rows={len(df_pairs)}")
    summary["metadata_rows"] = len(df_meta)
    summary["pair_rows"] = len(df_pairs)

    missing_meta = _check_columns(df_meta, _PRETRAIN_METADATA_COLS, "pretrain/metadata")
    missing_pairs = _check_columns(df_pairs, _PRETRAIN_NEGATIVE_COLS, "pretrain/pairs")
    summary["warnings"] += len(missing_meta) + len(missing_pairs)

    # 3. Graph file checks
    anchor_ids = df_pairs["anchor_sample_id"].astype(str).unique().tolist()
    neg_ids = df_pairs["negative_sample_id"].astype(str).unique().tolist()
    all_ids = list(set(anchor_ids + neg_ids))
    found, missing_graphs = _check_graph_files(graph_dir, all_ids, "pretrain/graphs", max_broken_check)
    summary["graph_found"] = found
    summary["graph_missing"] = missing_graphs
    summary["warnings"] += int(missing_graphs > 0)

    # 4. Filter pairs with missing graphs
    graph_ids = {p.stem for p in graph_dir.glob("*.pt")}
    valid_mask = (
        df_pairs["anchor_sample_id"].astype(str).isin(graph_ids) &
        df_pairs["negative_sample_id"].astype(str).isin(graph_ids)
    )
    n_invalid = int((~valid_mask).sum())
    if n_invalid > 0:
        print(f"[VALIDATE][WARN] pretrain: {n_invalid} pairs have missing graphs; they will be dropped.")
        summary["pairs_dropped"] = n_invalid
        summary["warnings"] += 1
    else:
        summary["pairs_dropped"] = 0

    # 5. NT supervision (optional)
    if nt_supervision_path and Path(nt_supervision_path).exists():
        df_nt = pd.read_parquet(nt_supervision_path)
        print(f"[VALIDATE][OK] nt_supervision rows={len(df_nt)}")
        summary["nt_supervision_rows"] = len(df_nt)
    else:
        if nt_supervision_path:
            print(f"[VALIDATE][WARN] nt_supervision not found: {nt_supervision_path}")
            summary["warnings"] += 1

    if raise_on_empty and (found == 0 or summary["pair_rows"] == 0):
        raise RuntimeError("Pretrain dataset is empty after validation.")

    print(f"[VALIDATE] === Pretrain Check Done: errors={summary['errors']} warnings={summary['warnings']} ===\n")
    return summary


def validate_finetune_data(
    metadata_path: str | Path,
    pair_file: str | Path,
    negative_samples_path: str | Path,
    raise_on_empty: bool = True,
) -> dict:
    """Run all finetune data integrity checks.

    Returns a summary dict with issue counts.
    """
    metadata_path = Path(metadata_path)
    pair_file = Path(pair_file)
    negative_samples_path = Path(negative_samples_path)

    print("[VALIDATE] === Finetune Data Integrity Check ===")
    summary: dict = {"errors": 0, "warnings": 0}

    for p, label in [
        (metadata_path, "metadata"), (pair_file, "pair_file"),
        (negative_samples_path, "negative_samples"),
    ]:
        if not p.exists():
            print(f"[VALIDATE][ERROR] {label} not found: {p}")
            summary["errors"] += 1
    if summary["errors"] > 0:
        raise RuntimeError("Finetune data paths missing. See logs above.")

    df_meta = pd.read_parquet(metadata_path)
    df_pairs = pd.read_parquet(pair_file)
    df_neg = pd.read_parquet(negative_samples_path)
    print(f"[VALIDATE] metadata rows={len(df_meta)} pair rows={len(df_pairs)} neg_samples rows={len(df_neg)}")
    summary["metadata_rows"] = len(df_meta)
    summary["pair_rows"] = len(df_pairs)
    summary["neg_sample_rows"] = len(df_neg)

    missing_meta = _check_columns(df_meta, _FINETUNE_METADATA_COLS, "finetune/metadata")
    missing_pairs = _check_columns(df_pairs, _FINETUNE_NEGATIVE_COLS, "finetune/pairs")
    missing_neg = _check_columns(df_neg, _FINETUNE_NEG_SAMPLE_COLS, "finetune/neg_samples")
    summary["warnings"] += len(missing_meta) + len(missing_pairs) + len(missing_neg)

    _check_finetune_split_contract(df_meta, summary)
    _check_finetune_pair_contract(df_pairs, df_meta, df_neg, summary)

    # Graph file existence from the graph_path column
    if "graph_path" in df_meta.columns:
        meta_paths = df_meta["graph_path"].astype(str).tolist()
        missing_meta_graphs = [p for p in meta_paths if not Path(p).exists()]
        if missing_meta_graphs:
            print(f"[VALIDATE][WARN] finetune/metadata: {len(missing_meta_graphs)} graph paths do not exist.")
            summary["warnings"] += 1
        else:
            print(f"[VALIDATE][OK] finetune/metadata: all {len(meta_paths)} graph paths exist.")

    if "graph_path" in df_neg.columns:
        neg_paths = df_neg["graph_path"].astype(str).tolist()
        missing_neg_graphs = [p for p in neg_paths if not Path(p).exists()]
        if missing_neg_graphs:
            print(f"[VALIDATE][WARN] finetune/neg_samples: {len(missing_neg_graphs)} graph paths do not exist.")
            summary["warnings"] += 1
        else:
            print(f"[VALIDATE][OK] finetune/neg_samples: all {len(neg_paths)} graph paths exist.")

    # Check no cross-PDB pairs
    if len(df_pairs) > 0 and "pdb_id" in df_meta.columns:
        _check_no_cross_pdb_negatives(df_pairs, df_meta, "finetune/pairs")

    # Branch distribution
    if "branch" in df_meta.columns:
        branch_counts = df_meta["branch"].astype(str).value_counts().to_dict()
        print(f"[VALIDATE][INFO] branch_counts={branch_counts}")
        summary["branch_counts"] = branch_counts

    if raise_on_empty and len(df_meta) == 0:
        raise RuntimeError("Finetune metadata is empty after validation.")

    print(f"[VALIDATE] === Finetune Check Done: errors={summary['errors']} warnings={summary['warnings']} ===\n")
    return summary
