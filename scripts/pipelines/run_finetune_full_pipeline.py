#!/usr/bin/env python
from __future__ import annotations

import argparse
import os
import subprocess
import sys
from datetime import datetime
from pathlib import Path
import torch


def _ts() -> str:
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def _log(stage: str, msg: str) -> None:
    print(f"[{_ts()}] [{stage}] {msg}", flush=True)


def _run(stage: str, cmd: list[str], cwd: Path, env: dict[str, str] | None = None) -> None:
    _log(stage, "START")
    _log(stage, "CMD: " + " ".join(cmd))
    p = subprocess.Popen(
        cmd,
        cwd=str(cwd),
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        universal_newlines=True,
        encoding="utf-8",
        errors="replace",
    )
    assert p.stdout is not None
    for line in p.stdout:
        msg = line.rstrip()
        try:
            msg = msg.encode(sys.stdout.encoding or "utf-8", errors="replace").decode(sys.stdout.encoding or "utf-8", errors="replace")
        except Exception:
            msg = msg.encode("ascii", errors="replace").decode("ascii", errors="replace")
        print(f"[{stage}] {msg}", flush=True)
    rc = p.wait()
    if rc != 0:
        raise RuntimeError(f"{stage} failed with exit code {rc}")
    _log(stage, "DONE")


def _resolve_pretrained_ckpt(root: Path, ckpt_arg: str) -> Path:
    if ckpt_arg:
        p = (root / ckpt_arg).resolve() if not Path(ckpt_arg).is_absolute() else Path(ckpt_arg)
        if not p.exists():
            raise FileNotFoundError(f"pretrained checkpoint not found: {p}")
        return p

    candidates = [
        root / "data" / "pretrain_unified" / "checkpoints" / "best.pt",
        root / "data" / "pretrain_v2" / "gold_v2_checkpoints" / "best.pt",
        root / "data" / "pretrain_v1" / "checkpoints" / "best.pt",
    ]
    for p in candidates:
        if p.exists():
            return p.resolve()
    raise FileNotFoundError("No pretrained checkpoint found in default locations.")


def _infer_dims_from_ckpt(ckpt_path: Path) -> tuple[int, int]:
    ckpt = torch.load(ckpt_path, map_location="cpu", weights_only=False)
    state_dict = ckpt.get("model_state_dict", ckpt)
    w_in = state_dict.get("protein_encoder.geo_encoder.input_proj.0.weight")
    if not torch.is_tensor(w_in) or w_in.dim() != 2:
        raise RuntimeError(f"Cannot infer atom_feature_dim from checkpoint: {ckpt_path}")
    atom_feature_dim = int(w_in.shape[1])
    if atom_feature_dim == 93:
        lock_dim = 29
    elif atom_feature_dim == 671:
        lock_dim = 31
    else:
        lock_dim = min(31, atom_feature_dim)
    return atom_feature_dim, lock_dim


def _auto_resume_checkpoint(checkpoints_dir: Path) -> str:
    if not checkpoints_dir.exists():
        return ""
    cands = sorted(checkpoints_dir.glob("ema_checkpoint_epoch_*.pt"))
    if cands:
        return str(cands[-1].resolve())
    best = checkpoints_dir / "best_finetune_model.pt"
    if best.exists():
        return str(best.resolve())
    return ""


def main() -> None:
    ap = argparse.ArgumentParser(description="One-shot finetune pipeline: build dataset + train.")
    ap.add_argument("--af3_dir", default="sandbox/af3_complexes")
    ap.add_argument("--rcsb_dir", default="sandbox/rcsb_complexes")
    ap.add_argument("--aptamer_csv", default="sandbox/aptamers.csv")
    ap.add_argument("--output_root", default="data/finetune/sandbox_bootstrap")
    ap.add_argument("--pretrained_ckpt", default="")
    ap.add_argument("--epochs", type=int, default=300)
    ap.add_argument("--batch_size", type=int, default=1)
    ap.add_argument("--grad_accum", type=int, default=4)
    ap.add_argument("--lr", type=float, default=2e-5)
    ap.add_argument("--max_lr", type=float, default=5e-5)
    ap.add_argument("--warmup_epochs", type=int, default=10)
    ap.add_argument("--early_patience", type=int, default=60)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--target_feature_dim", type=int, default=0, help="0 means infer from pretrained checkpoint.")
    ap.add_argument("--lock_feature_dim", type=int, default=0, help="0 means infer from pretrained checkpoint.")
    ap.add_argument("--max_models_per_uniprot", type=int, default=2)
    ap.add_argument("--convert_u_to_t", action="store_true")
    ap.add_argument("--use_esm2", action="store_true")
    ap.add_argument("--esm2_device", default="cuda", choices=["cuda", "cpu"])
    ap.add_argument("--resume_finetune", default="")
    ap.add_argument("--resume_auto", action="store_true")
    ap.add_argument("--resume_build", action="store_true")
    ap.add_argument("--skip_build", action="store_true")
    ap.add_argument("--use_rcsb_base", action="store_true")
    ap.add_argument("--num_workers", type=int, default=0)
    ap.add_argument("--prefetch_factor", type=int, default=2)
    ap.add_argument("--persistent_workers", action="store_true")
    ap.add_argument("--curriculum", action="store_true")
    ap.add_argument("--use_reverse_complement", action="store_true")
    args = ap.parse_args()
    if not args.use_rcsb_base:
        raise RuntimeError("RCSB structural supervision is required. Re-run with --use_rcsb_base.")

    root = Path(__file__).resolve().parents[2]
    pretrained_ckpt = _resolve_pretrained_ckpt(root, args.pretrained_ckpt)
    infer_atom_dim, infer_lock_dim = _infer_dims_from_ckpt(pretrained_ckpt)
    target_feature_dim = int(args.target_feature_dim) if int(args.target_feature_dim) > 0 else int(infer_atom_dim)
    lock_feature_dim = int(args.lock_feature_dim) if int(args.lock_feature_dim) > 0 else int(infer_lock_dim)

    output_root = (root / args.output_root).resolve() if not Path(args.output_root).is_absolute() else Path(args.output_root)
    checkpoints_dir = output_root / "checkpoints"
    checkpoints_dir.mkdir(parents=True, exist_ok=True)
    _log("INIT", f"pretrained_ckpt={pretrained_ckpt}")
    _log("INIT", f"target_feature_dim={target_feature_dim} lock_feature_dim={lock_feature_dim}")

    env = os.environ.copy()
    env["KMP_DUPLICATE_LIB_OK"] = "TRUE"

    if not args.skip_build:
        cmd_build = [
            sys.executable,
            str(root / "scripts" / "pipelines" / "build_finetune_from_sandbox.py"),
            "--af3_dir",
            args.af3_dir,
            "--rcsb_dir",
            args.rcsb_dir,
            "--aptamer_csv",
            args.aptamer_csv,
            "--output_root",
            str(output_root),
            "--target_feature_dim",
            str(target_feature_dim),
            "--lock_feature_dim",
            str(lock_feature_dim),
            "--max_models_per_uniprot",
            str(args.max_models_per_uniprot),
            "--seed",
            str(args.seed),
        ]
        if args.resume_build:
            cmd_build.append("--resume")
        if args.convert_u_to_t:
            cmd_build.append("--convert_u_to_t")
        if args.use_esm2:
            cmd_build.extend(["--use_esm2", "--esm_backend", "fair_esm", "--esm2_device", args.esm2_device])
        if args.use_rcsb_base:
            cmd_build.append("--use_rcsb_base")
        _run("BUILD", cmd_build, root, env=env)
    else:
        _log("BUILD", "SKIP (--skip_build)")

    meta_csv = output_root / "finetune_metadata.csv"
    graph_dir = output_root / "final_graphs"
    neg_dir = output_root / "hard_negatives"
    neg_csv = output_root / "hard_negatives.csv"
    splits_dir = output_root / "splits"

    cmd_train = [
        sys.executable,
        str(root / "scripts" / "modeling" / "finetune" / "finetune_contrastive.py"),
        "--pretrained_ckpt",
        str(pretrained_ckpt),
        "--graph_dir",
        str(graph_dir),
        "--csv_file",
        str(meta_csv),
        "--hard_neg_dir",
        str(neg_dir),
        "--hard_neg_csv",
        str(neg_csv),
        "--splits_dir",
        str(splits_dir),
        "--output_dir",
        str(checkpoints_dir),
        "--epochs",
        str(args.epochs),
        "--batch_size",
        str(args.batch_size),
        "--grad_accum",
        str(args.grad_accum),
        "--lr",
        str(args.lr),
        "--max_lr",
        str(args.max_lr),
        "--warmup_epochs",
        str(args.warmup_epochs),
        "--early_patience",
        str(args.early_patience),
        "--num_workers",
        str(args.num_workers),
        "--prefetch_factor",
        str(args.prefetch_factor),
    ]
    if args.use_reverse_complement:
        cmd_train.append("--use_reverse_complement")
    if args.persistent_workers:
        cmd_train.append("--persistent_workers")
    if args.curriculum:
        cmd_train.append("--curriculum")
    resume_ckpt = args.resume_finetune
    if args.resume_auto and not resume_ckpt:
        resume_ckpt = _auto_resume_checkpoint(checkpoints_dir)
        if resume_ckpt:
            _log("TRAIN", f"auto resume checkpoint={resume_ckpt}")
    if resume_ckpt:
        cmd_train.extend(["--resume", resume_ckpt])

    _run("TRAIN", cmd_train, root, env=env)
    _log("DONE", f"checkpoints_dir={checkpoints_dir}")


if __name__ == "__main__":
    main()
