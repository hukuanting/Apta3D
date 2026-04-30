import argparse
import os
import subprocess
import sys
from datetime import datetime
from pathlib import Path
from typing import List


def _ts() -> str:
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def _print(msg: str) -> None:
    print(f"[{_ts()}] {msg}", flush=True)


def _run_command(stage: str, cmd: List[str], cwd: Path) -> None:
    _print(f"[{stage}] START")
    _print(f"[{stage}] CMD: {' '.join(cmd)}")
    env = os.environ.copy()
    # Workaround for mixed OpenMP runtimes (libomp/libiomp) from scientific deps on Windows.
    env.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")
    env.setdefault("KMP_WARNINGS", "FALSE")
    proc = subprocess.Popen(
        cmd,
        cwd=str(cwd),
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        bufsize=1,
    )
    assert proc.stdout is not None
    for line in proc.stdout:
        print(f"[{stage}] {line.rstrip()}", flush=True)
    code = proc.wait()
    if code != 0:
        raise RuntimeError(f"{stage} failed with exit code {code}")
    _print(f"[{stage}] DONE")


def _cleanup_intermediate(final_dir: Path) -> None:
    runtime_dir = final_dir / "runtime_physics"
    if runtime_dir.exists():
        _print(f"[CLEANUP] removing {runtime_dir}")
        subprocess.run(
            [sys.executable, "-c", f"import shutil; shutil.rmtree(r'{runtime_dir}', ignore_errors=True)"],
            check=True,
        )


def _require_output_files(final_dir: Path) -> None:
    required = [
        final_dir / "metadata.parquet",
        final_dir / "contacts.parquet",
        final_dir / "processing_report.json",
        final_dir / "errors.csv",
        final_dir / "splits" / "train.txt",
        final_dir / "splits" / "val.txt",
        final_dir / "splits" / "test.txt",
    ]
    missing = [str(p) for p in required if not p.exists()]
    if missing:
        raise RuntimeError(f"Missing preprocessing outputs: {missing}")
    graph_count = len(list((final_dir / "graphs").glob("*.pt")))
    if graph_count == 0:
        raise RuntimeError("No graph .pt files were produced.")
    _print(f"[CHECK] graph_count={graph_count}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Run full pretrain_v1 pipeline: preprocess then train.")
    parser.add_argument(
        "--project_root",
        default=r"C:\Users\User\Desktop\mLab\code\project",
        help="Project root directory.",
    )
    parser.add_argument(
        "--input_dir",
        default=r"C:\Users\User\Desktop\mLab\code\project\data\pretrain_v1\pdb_complexes",
        help="Raw CIF directory.",
    )
    parser.add_argument(
        "--final_dir",
        default=r"C:\Users\User\Desktop\mLab\code\project\data\pretrain_v1\final",
        help="Preprocessed dataset output directory.",
    )
    parser.add_argument(
        "--checkpoints_dir",
        default=r"C:\Users\User\Desktop\mLab\code\project\data\pretrain_v1\checkpoints",
        help="Training checkpoints directory.",
    )
    parser.add_argument(
        "--apbs_exe",
        default=r"C:\Users\User\Desktop\mLab\code\project\APBS-3.0.0_Windows\bin\apbs.exe",
        help="APBS executable path.",
    )
    parser.add_argument("--python_exe", default=sys.executable, help="Python executable for subprocess jobs.")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--cutoff", type=float, default=5.0)
    parser.add_argument("--esm2_target_dim", type=int, default=640)
    parser.add_argument("--esm2_device", default="auto", choices=["auto", "cpu", "cuda"])
    parser.add_argument("--epochs", type=int, default=1000)
    parser.add_argument("--batch_size", type=int, default=4)
    parser.add_argument("--max_seq_len", type=int, default=150)
    parser.add_argument("--val_split", type=float, default=0.1)
    parser.add_argument("--lr", type=float, default=1e-4)
    parser.add_argument("--weight_decay", type=float, default=0.01)
    parser.add_argument("--lambda_struct", type=float, default=0.05)
    parser.add_argument("--lambda_contact", type=float, default=0.5)
    parser.add_argument("--lock_feature_scale", type=float, default=1.0)
    parser.add_argument("--esm_feature_scale", type=float, default=0.35)
    parser.add_argument("--esm_proj_dim", type=int, default=64)
    parser.add_argument("--esm_gate_init", type=float, default=0.1)
    parser.add_argument("--esm_gate_max", type=float, default=0.3)
    parser.add_argument("--freeze_esm_epochs", type=int, default=1)
    parser.add_argument("--grad_accum_steps", type=int, default=2)
    parser.add_argument("--warmup_ratio", type=float, default=0.1)
    parser.add_argument("--min_lr_ratio", type=float, default=0.05)
    parser.add_argument("--max_grad_norm", type=float, default=1.0)
    parser.add_argument("--num_workers", type=int, default=20)
    parser.add_argument("--prefetch_factor", type=int, default=4)
    parser.add_argument("--early_stop_patience", type=int, default=60)
    parser.add_argument("--early_stop_min_delta", type=float, default=1e-4)
    parser.add_argument("--early_stop_start_epoch", type=int, default=50)
    parser.add_argument("--disable_amp", action="store_true")
    parser.add_argument("--resume", action="store_true", help="Resume preprocess/train from existing checkpoints.")
    args = parser.parse_args()

    project_root = Path(args.project_root).resolve()
    input_dir = Path(args.input_dir).resolve()
    final_dir = Path(args.final_dir).resolve()
    checkpoints_dir = Path(args.checkpoints_dir).resolve()
    resolved_esm2_device = args.esm2_device
    if resolved_esm2_device == "auto":
        try:
            import torch  # local import to avoid hard dependency at module import time

            resolved_esm2_device = "cuda" if torch.cuda.is_available() else "cpu"
        except Exception:
            resolved_esm2_device = "cpu"
    _print(f"[INIT] esm2_device={resolved_esm2_device} num_workers={args.num_workers}")

    if not input_dir.exists():
        raise FileNotFoundError(f"Input directory not found: {input_dir}")

    final_dir.mkdir(parents=True, exist_ok=True)
    checkpoints_dir.mkdir(parents=True, exist_ok=True)

    cif_count = len(list(input_dir.glob("*.cif")))
    _print(f"[INIT] cif_count={cif_count}")
    if cif_count == 0:
        raise RuntimeError("No .cif files found in input_dir.")

    preprocess_cmd = [
        args.python_exe,
        "sandbox/build_lock_feature_dataset.py",
        "--input_dir",
        str(input_dir),
        "--output_dir",
        str(final_dir),
        "--dataset_type",
        "pretrain_v1",
        "--max_files",
        "0",
        "--seed",
        str(args.seed),
        "--cutoff",
        str(args.cutoff),
        "--use_esm2",
        "--esm_backend",
        "fair_esm",
        "--esm2_device",
        resolved_esm2_device,
        "--esm2_target_dim",
        str(args.esm2_target_dim),
        "--strict_mode",
        "--use_physics_tools",
        "--apbs_exe",
        args.apbs_exe,
        "--esm_fusion_mode",
        "concat",
        "--cleanup_runtime_physics",
    ]
    if args.resume:
        preprocess_cmd.append("--resume")
    _run_command("PREPROCESS", preprocess_cmd, project_root)
    _require_output_files(final_dir)
    _cleanup_intermediate(final_dir)

    train_cmd = [
        args.python_exe,
        "scripts/modeling/pretrain_v1/train_pretrain_v1.py",
        "--dataset_root",
        str(final_dir),
        "--output_dir",
        str(checkpoints_dir),
        "--epochs",
        str(args.epochs),
        "--batch_size",
        str(args.batch_size),
        "--max_seq_len",
        str(args.max_seq_len),
        "--val_split",
        str(args.val_split),
        "--lr",
        str(args.lr),
        "--weight_decay",
        str(args.weight_decay),
        "--lambda_struct",
        str(args.lambda_struct),
        "--lambda_contact",
        str(args.lambda_contact),
        "--lock_feature_scale",
        str(args.lock_feature_scale),
        "--esm_feature_scale",
        str(args.esm_feature_scale),
        "--esm_proj_dim",
        str(args.esm_proj_dim),
        "--esm_gate_init",
        str(args.esm_gate_init),
        "--esm_gate_max",
        str(args.esm_gate_max),
        "--freeze_esm_epochs",
        str(args.freeze_esm_epochs),
        "--grad_accum_steps",
        str(args.grad_accum_steps),
        "--warmup_ratio",
        str(args.warmup_ratio),
        "--min_lr_ratio",
        str(args.min_lr_ratio),
        "--max_grad_norm",
        str(args.max_grad_norm),
        "--num_workers",
        str(args.num_workers),
        "--prefetch_factor",
        str(args.prefetch_factor),
        "--early_stop_patience",
        str(args.early_stop_patience),
        "--early_stop_min_delta",
        str(args.early_stop_min_delta),
        "--early_stop_start_epoch",
        str(args.early_stop_start_epoch),
        "--seed",
        str(args.seed),
        "--rotation_aug",
    ]
    if not args.disable_amp:
        train_cmd.append("--use_amp")
    if args.resume:
        latest_ckpt = checkpoints_dir / "latest.pt"
        if latest_ckpt.exists():
            train_cmd.append("--resume")
            _print(f"[TRAIN] resume enabled from {latest_ckpt}")
        else:
            _print(f"[TRAIN] resume requested but checkpoint missing: {latest_ckpt}; fallback to fresh training")
    _run_command("TRAIN", train_cmd, project_root)

    best_pt = checkpoints_dir / "best.pt"
    latest_pt = checkpoints_dir / "latest.pt"
    _print(f"[FINAL] best_exists={best_pt.exists()} latest_exists={latest_pt.exists()}")
    _print("[FINAL] pipeline completed")


if __name__ == "__main__":
    main()
