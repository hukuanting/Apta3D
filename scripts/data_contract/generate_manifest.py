import argparse
import hashlib
import json
import os
import subprocess
from datetime import datetime, timezone
from pathlib import Path


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _git_commit(cwd: Path) -> str:
    try:
        out = subprocess.check_output(
            ["git", "rev-parse", "HEAD"],
            cwd=str(cwd),
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
        return out
    except Exception:
        return "unknown"


def _collect_artifacts(dataset_root: Path) -> dict:
    artifacts = {}
    for rel in [
        "metadata.parquet",
        "contacts.parquet",
        "splits/train.txt",
        "splits/val.txt",
        "splits/test.txt",
    ]:
        p = dataset_root / rel
        if p.exists() and p.is_file():
            artifacts[rel] = {
                "size_bytes": p.stat().st_size,
                "sha256": _sha256(p),
            }
    graphs = dataset_root / "graphs"
    if graphs.exists() and graphs.is_dir():
        n_files = sum(1 for _ in graphs.glob("*.pt"))
        artifacts["graphs"] = {"num_pt_files": n_files}
    return artifacts


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate dataset manifest for versioned data contracts.")
    parser.add_argument("--dataset_root", required=True, help="Path to dataset root, e.g. data/pretrain_v2")
    parser.add_argument("--dataset_version", required=True, help="Dataset version name")
    parser.add_argument("--source", required=True, help="Raw data source description")
    parser.add_argument("--notes", default="", help="Optional notes")
    parser.add_argument("--force", action="store_true", help="Overwrite existing manifest.json")
    args = parser.parse_args()

    dataset_root = Path(args.dataset_root).resolve()
    if not dataset_root.exists():
        raise FileNotFoundError(f"Dataset root not found: {dataset_root}")

    manifest_path = dataset_root / "manifest.json"
    if manifest_path.exists() and not args.force:
        raise FileExistsError(f"{manifest_path} exists. Use --force to overwrite.")

    manifest = {
        "dataset_version": args.dataset_version,
        "dataset_root": str(dataset_root),
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "source": args.source,
        "notes": args.notes,
        "git_commit": _git_commit(Path.cwd()),
        "python": os.sys.version.split()[0],
        "artifacts": _collect_artifacts(dataset_root),
    }

    with manifest_path.open("w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)

    print(f"[OK] Manifest generated: {manifest_path}")


if __name__ == "__main__":
    main()

