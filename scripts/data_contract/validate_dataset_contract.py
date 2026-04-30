import argparse
import json
import re
import sys
from pathlib import Path

import pandas as pd


def _read_split_ids(path: Path) -> set:
    ids = set()
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if s:
                ids.add(s)
    return ids


def _require_columns(df: pd.DataFrame, required: list, table_name: str, errors: list) -> None:
    missing = [c for c in required if c not in df.columns]
    if missing:
        errors.append(f"{table_name}: missing columns: {missing}")


def validate(dataset_root: Path, schema: dict) -> list:
    errors = []
    warnings = []

    # 1) Artifacts
    for rel in schema.get("required_artifacts", []):
        p = dataset_root / rel
        if not p.exists():
            errors.append(f"missing artifact: {rel}")

    # Stop early if required files are not present.
    metadata_pq = dataset_root / "metadata.parquet"
    contacts_pq = dataset_root / "contacts.parquet"
    if not metadata_pq.exists() or not contacts_pq.exists():
        return errors + warnings

    # 2) Parquet columns
    try:
        df_meta = pd.read_parquet(metadata_pq)
    except Exception as e:
        errors.append(f"failed to read metadata.parquet: {e}")
        return errors + warnings

    try:
        df_contact = pd.read_parquet(contacts_pq)
    except Exception as e:
        errors.append(f"failed to read contacts.parquet: {e}")
        return errors + warnings

    _require_columns(df_meta, schema.get("metadata_required_columns", []), "metadata.parquet", errors)
    _require_columns(df_contact, schema.get("contacts_required_columns", []), "contacts.parquet", errors)

    # 3) sample_id format
    sample_id_col = "sample_id"
    regex = schema.get("sample_id_regex")
    if sample_id_col in df_meta.columns and regex:
        rx = re.compile(regex)
        bad_ids = [sid for sid in df_meta[sample_id_col].astype(str).tolist() if rx.match(sid) is None]
        if bad_ids:
            errors.append(f"metadata.parquet: invalid sample_id format count={len(bad_ids)}")

    # 4) split consistency
    split_dir = dataset_root / "splits"
    split_files = {
        "train": split_dir / "train.txt",
        "val": split_dir / "val.txt",
        "test": split_dir / "test.txt",
    }
    if all(p.exists() for p in split_files.values()) and sample_id_col in df_meta.columns:
        meta_ids = set(df_meta[sample_id_col].astype(str).tolist())
        train_ids = _read_split_ids(split_files["train"])
        val_ids = _read_split_ids(split_files["val"])
        test_ids = _read_split_ids(split_files["test"])

        # No overlap across splits
        if train_ids & val_ids:
            errors.append("split overlap: train and val")
        if train_ids & test_ids:
            errors.append("split overlap: train and test")
        if val_ids & test_ids:
            errors.append("split overlap: val and test")

        split_union = train_ids | val_ids | test_ids
        missing_in_splits = meta_ids - split_union
        unknown_in_splits = split_union - meta_ids
        if missing_in_splits:
            warnings.append(f"sample_ids missing in splits: {len(missing_in_splits)}")
        if unknown_in_splits:
            errors.append(f"split contains unknown sample_ids: {len(unknown_in_splits)}")

    # 5) graph linkage sanity
    graph_dir = dataset_root / "graphs"
    if graph_dir.exists() and graph_dir.is_dir() and sample_id_col in df_meta.columns:
        meta_ids = set(df_meta[sample_id_col].astype(str).tolist())
        graph_ids = set(p.stem for p in graph_dir.glob("*.pt"))
        if not graph_ids:
            warnings.append("graphs directory exists but no *.pt files found")
        missing_graphs = meta_ids - graph_ids
        if missing_graphs:
            warnings.append(f"samples without graph pt: {len(missing_graphs)}")

    return errors + warnings


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate dataset against AptaGen-3D data contract schema.")
    parser.add_argument("--dataset_root", required=True, help="Dataset root path")
    parser.add_argument("--schema", required=True, help="JSON schema path in configs/data_contract")
    args = parser.parse_args()

    dataset_root = Path(args.dataset_root).resolve()
    schema_path = Path(args.schema).resolve()
    if not dataset_root.exists():
        raise FileNotFoundError(f"dataset_root not found: {dataset_root}")
    if not schema_path.exists():
        raise FileNotFoundError(f"schema not found: {schema_path}")

    with schema_path.open("r", encoding="utf-8") as f:
        schema = json.load(f)

    messages = validate(dataset_root, schema)

    errors = [m for m in messages if m.startswith("missing artifact:") or m.startswith("failed") or m.startswith("metadata.parquet: missing") or m.startswith("contacts.parquet: missing") or m.startswith("split overlap:") or m.startswith("split contains unknown") or m.startswith("metadata.parquet: invalid")]
    warnings = [m for m in messages if m not in errors]

    for m in warnings:
        print(f"[WARN] {m}")
    for m in errors:
        print(f"[ERROR] {m}")

    if errors:
        print("[FAIL] Dataset contract validation failed.")
        sys.exit(1)
    print("[OK] Dataset contract validation passed.")


if __name__ == "__main__":
    main()

