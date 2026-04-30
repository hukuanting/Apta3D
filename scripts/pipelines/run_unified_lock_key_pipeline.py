#!/usr/bin/env python
from __future__ import annotations

import argparse
import subprocess
import sys
from datetime import datetime
from pathlib import Path


def _ts() -> str:
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def _log(msg: str) -> None:
    print(f"[{_ts()}] {msg}", flush=True)


def _run(cmd: list[str], cwd: Path) -> None:
    _log("CMD: " + " ".join(cmd))
    p = subprocess.Popen(
        cmd,
        cwd=str(cwd),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        encoding="utf-8",
        errors="replace",
        bufsize=1,
    )
    assert p.stdout is not None
    for line in p.stdout:
        print(f"[TRAIN] {line.rstrip()}", flush=True)
    code = p.wait()
    if code != 0:
        raise RuntimeError(f"Unified training failed with exit code {code}")


def main() -> None:
    ap = argparse.ArgumentParser(description="Run unified lock-key training in one command.")
    ap.add_argument("--dataset_root", default="data/pretrain_v2/gold_v2_final_clean_b2")
    ap.add_argument("--pair_file", default="data/pretrain_v2/gold_v2_final_clean_b2/hard_neg_020_dedup/hard_negative_pairs.parquet")
    ap.add_argument("--output_dir", default="data/pretrain_unified/checkpoints")
    args, passthrough = ap.parse_known_args()

    project_root = Path(__file__).resolve().parents[2]
    train_script = project_root / "scripts" / "modeling" / "unified" / "train_unified_lock_key.py"
    if not train_script.exists():
        raise FileNotFoundError(train_script)

    cmd = [
        sys.executable,
        str(train_script),
        "--dataset_root",
        str(Path(args.dataset_root)),
        "--pair_file",
        str(Path(args.pair_file)),
        "--output_dir",
        str(Path(args.output_dir)),
    ] + passthrough

    _log("[START] unified lock-key training")
    _run(cmd, cwd=project_root)
    _log("[DONE] unified lock-key training complete")


if __name__ == "__main__":
    main()

