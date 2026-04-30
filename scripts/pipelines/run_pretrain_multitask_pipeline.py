import argparse
import json
import os
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path
from typing import List
import shutil
import random
from concurrent.futures import ThreadPoolExecutor, as_completed

import pandas as pd


def _ts() -> str:
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def _print(msg: str) -> None:
    print(f"[{_ts()}] {msg}", flush=True)


def _run_command(stage: str, cmd: List[str], cwd: Path) -> None:
    _print(f"[{stage}] START")
    _print(f"[{stage}] CMD: {' '.join(cmd)}")
    env = os.environ.copy()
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


def _run_command_capture(cmd: List[str], cwd: Path):
    env = os.environ.copy()
    env.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")
    env.setdefault("KMP_WARNINGS", "FALSE")
    proc = subprocess.run(
        cmd,
        cwd=str(cwd),
        env=env,
        capture_output=True,
        text=True,
    )
    out = (proc.stdout or "")
    if proc.stderr:
        out = out + ("\n" if out else "") + proc.stderr
    return proc.returncode, out


def _count_shard_graphs(progress_root: Path):
    shards = sorted([p for p in progress_root.glob("shard_*") if p.is_dir()])
    if not shards:
        return 0, 0, 0
    total_graphs = 0
    done_shards = 0
    for sd in shards:
        if (sd / "metadata.parquet").exists():
            done_shards += 1
        gdir = sd / "graphs"
        if gdir.exists():
            total_graphs += len(list(gdir.glob("*.pt")))
    return total_graphs, done_shards, len(shards)


def _run_commands_parallel(
    stage: str,
    jobs: List[tuple[str, List[str]]],
    cwd: Path,
    max_workers: int,
    log_dir: Path,
    progress_root: Path | None = None,
    heartbeat_sec: int = 45,
) -> None:
    if not jobs:
        return
    log_dir.mkdir(parents=True, exist_ok=True)
    workers = max(1, min(int(max_workers), len(jobs)))
    _print(f"[{stage}] START parallel jobs={len(jobs)} workers={workers}")
    with ThreadPoolExecutor(max_workers=workers) as ex:
        fut_map = {
            ex.submit(_run_command_capture, cmd, cwd): (name, cmd)
            for name, cmd in jobs
        }
        pending = set(fut_map.keys())
        completed = 0
        last_heartbeat = time.time()
        while pending:
            done_now = []
            for fut in list(pending):
                if fut.done():
                    done_now.append(fut)
            if not done_now:
                now = time.time()
                if progress_root is not None and (now - last_heartbeat) >= max(10, int(heartbeat_sec)):
                    total_graphs, done_shards, shard_count = _count_shard_graphs(progress_root)
                    _print(
                        f"[{stage}] progress jobs_done={completed}/{len(jobs)} "
                        f"shards_done={done_shards}/{shard_count} graphs={total_graphs}"
                    )
                    last_heartbeat = now
                time.sleep(1.0)
                continue
            for fut in done_now:
                pending.remove(fut)
                name, cmd = fut_map[fut]
                code, out = fut.result()
                completed += 1
                log_path = log_dir / f"{name}.log"
                log_path.write_text(out or "", encoding="utf-8", errors="ignore")
                if code != 0:
                    raise RuntimeError(
                        f"{stage} job failed: {name} exit={code}. "
                        f"cmd={' '.join(cmd)} log={log_path}"
                    )
                tail = "\n".join((out or "").splitlines()[-3:])
                _print(f"[{stage}] DONE {name} ({completed}/{len(jobs)}) log={log_path}")
                if tail:
                    for ln in tail.splitlines():
                        print(f"[{stage}:{name}] {ln}", flush=True)
    _print(f"[{stage}] ALL DONE")


def _require_preprocess_outputs(final_dir: Path) -> None:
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
        raise RuntimeError(f"Missing preprocess outputs: {missing}")
    graph_count = len(list((final_dir / "graphs").glob("*.pt")))
    if graph_count == 0:
        raise RuntimeError("No graph .pt files were produced.")
    _print(f"[CHECK] graph_count={graph_count}")


def _write_basic_splits(sample_ids: List[str], splits_dir: Path, seed: int) -> None:
    rng = random.Random(seed)
    ids = sorted(sample_ids)
    rng.shuffle(ids)
    n = len(ids)
    n_train = int(0.8 * n)
    n_val = int(0.1 * n)
    tr = ids[:n_train]
    va = ids[n_train : n_train + n_val]
    te = ids[n_train + n_val :]
    splits_dir.mkdir(parents=True, exist_ok=True)
    (splits_dir / "train.txt").write_text("\n".join(tr) + ("\n" if tr else ""), encoding="utf-8")
    (splits_dir / "val.txt").write_text("\n".join(va) + ("\n" if va else ""), encoding="utf-8")
    (splits_dir / "test.txt").write_text("\n".join(te) + ("\n" if te else ""), encoding="utf-8")


def _merge_sharded_preprocess_outputs(shard_dirs: List[Path], final_dir: Path, seed: int) -> None:
    graphs_dir = final_dir / "graphs"
    splits_dir = final_dir / "splits"
    for p in [
        graphs_dir,
        splits_dir,
        final_dir / "metadata.parquet",
        final_dir / "contacts.parquet",
        final_dir / "processing_report.json",
        final_dir / "errors.csv",
    ]:
        if p.is_dir():
            shutil.rmtree(p, ignore_errors=True)
        elif p.exists():
            p.unlink(missing_ok=True)
    graphs_dir.mkdir(parents=True, exist_ok=True)
    splits_dir.mkdir(parents=True, exist_ok=True)

    meta_frames = []
    contact_frames = []
    err_frames = []
    reports = []
    graph_files = 0
    graph_dup = 0
    link_ok = 0
    copy_ok = 0
    for sd in shard_dirs:
        meta_p = sd / "metadata.parquet"
        contacts_p = sd / "contacts.parquet"
        report_p = sd / "processing_report.json"
        graphs_p = sd / "graphs"
        if not meta_p.exists() or not contacts_p.exists() or not report_p.exists() or not graphs_p.exists():
            raise RuntimeError(f"Shard output missing required files: {sd}")
        meta_frames.append(pd.read_parquet(meta_p))
        contact_frames.append(pd.read_parquet(contacts_p))
        try:
            reports.append(json.loads(report_p.read_text(encoding="utf-8")))
        except Exception:
            reports.append({})
        err_p = sd / "errors.csv"
        if err_p.exists():
            try:
                err_frames.append(pd.read_csv(err_p))
            except Exception:
                pass
        for g in graphs_p.glob("*.pt"):
            graph_files += 1
            dst = graphs_dir / g.name
            if dst.exists():
                graph_dup += 1
                continue
            try:
                os.link(g, dst)
                link_ok += 1
            except Exception:
                shutil.copy2(g, dst)
                copy_ok += 1

    if not meta_frames:
        raise RuntimeError("No shard metadata found to merge.")
    df_meta = pd.concat(meta_frames, ignore_index=True)
    if "sample_id" not in df_meta.columns:
        raise RuntimeError("Merged metadata missing sample_id.")
    df_meta["sample_id"] = df_meta["sample_id"].astype(str)
    df_meta = df_meta.drop_duplicates(subset=["sample_id"]).reset_index(drop=True)
    keep_ids = set(df_meta["sample_id"].tolist())

    df_contacts = pd.concat(contact_frames, ignore_index=True)
    if "sample_id" in df_contacts.columns:
        df_contacts["sample_id"] = df_contacts["sample_id"].astype(str)
        df_contacts = df_contacts[df_contacts["sample_id"].isin(keep_ids)].reset_index(drop=True)

    df_meta.to_parquet(final_dir / "metadata.parquet", index=False)
    df_contacts.to_parquet(final_dir / "contacts.parquet", index=False)
    _write_basic_splits(df_meta["sample_id"].astype(str).tolist(), splits_dir, seed=seed)

    if err_frames:
        pd.concat(err_frames, ignore_index=True).to_csv(final_dir / "errors.csv", index=False, encoding="utf-8")
    else:
        pd.DataFrame(columns=["pdb_id", "stage", "chain", "error"]).to_csv(
            final_dir / "errors.csv", index=False, encoding="utf-8"
        )

    def _sum_report(key: str) -> int:
        out = 0
        for r in reports:
            try:
                out += int(r.get(key, 0))
            except Exception:
                pass
        return out

    total_files = _sum_report("total_files")
    parse_ok = _sum_report("parse_ok_files")
    pairs_examined = _sum_report("total_pairs_examined")
    valid_pairs = _sum_report("valid_pairs_with_contacts")
    rep = {
        "sharded_preprocess": True,
        "shard_count": len(shard_dirs),
        "total_files": total_files,
        "parse_ok_files": parse_ok,
        "files_with_no_protein_chain": _sum_report("files_with_no_protein_chain"),
        "files_with_no_dna_chain": _sum_report("files_with_no_dna_chain"),
        "files_with_no_valid_pairs": _sum_report("files_with_no_valid_pairs"),
        "total_pairs_examined": pairs_examined,
        "valid_pairs_with_contacts": valid_pairs,
        "sample_count": int(len(df_meta)),
        "contact_row_count": int(len(df_contacts)),
        "parse_success_rate": round(parse_ok / max(1, total_files), 4),
        "pair_contact_success_rate": round(valid_pairs / max(1, pairs_examined), 4),
        "lock_feature_dim": int(df_meta["lock_feature_dim"].iloc[0]) if "lock_feature_dim" in df_meta.columns else -1,
        "esm_feature_dim": int(df_meta["esm_feature_dim"].iloc[0]) if "esm_feature_dim" in df_meta.columns else 0,
        "edge_feature_dim": int(df_meta["edge_feature_dim"].iloc[0]) if "edge_feature_dim" in df_meta.columns else 0,
        "graph_files_seen_total": int(graph_files),
        "graph_files_linked": int(link_ok),
        "graph_files_copied": int(copy_ok),
        "graph_files_duplicate_skipped": int(graph_dup),
    }
    final_dir.joinpath("processing_report.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")
    _print(
        f"[PREPROCESS_MERGE] samples={rep['sample_count']} contacts={rep['contact_row_count']} "
        f"graphs={len(list(graphs_dir.glob('*.pt')))} shards={len(shard_dirs)}"
    )


def _require_pair_outputs(pairs_dir: Path) -> Path:
    pair_file = pairs_dir / "hard_negative_pairs.parquet"
    stats_file = pairs_dir / "hard_negative_stats.json"
    if not stats_file.exists():
        alt = pairs_dir / "hard_negative_report.json"
        if alt.exists():
            stats_file = alt
    if not pair_file.exists():
        raise RuntimeError(f"Missing pair file: {pair_file}")
    if not stats_file.exists():
        raise RuntimeError(f"Missing stats file: {stats_file}")
    try:
        stats = json.loads(stats_file.read_text(encoding="utf-8"))
        _print(
            f"[CHECK] hard_neg coverage={stats.get('coverage')} "
            f"anchors={stats.get('anchors_total')} with_neg={stats.get('anchors_with_negatives')} "
            f"pairs={stats.get('pairs_total')}"
        )
    except Exception:
        _print(f"[CHECK] unable to parse stats json: {stats_file}")
    return pair_file


def _require_clean_outputs(clean_dir: Path) -> None:
    required = [
        clean_dir / "metadata.parquet",
        clean_dir / "contacts.parquet",
        clean_dir / "processing_report.json",
        clean_dir / "splits" / "train.txt",
        clean_dir / "splits" / "val.txt",
        clean_dir / "splits" / "test.txt",
    ]
    missing = [str(p) for p in required if not p.exists()]
    if missing:
        raise RuntimeError(f"Missing cleaned dataset outputs: {missing}")
    graph_count = len(list((clean_dir / "graphs").glob("*.pt")))
    if graph_count == 0:
        raise RuntimeError("No cleaned graph .pt files were produced.")
    _print(f"[CHECK] cleaned_graph_count={graph_count}")


def _cleanup_artifacts(
    final_dir: Path,
    pairs_dir: Path,
    checkpoints_dir: Path,
    cleanup_intermediate: bool,
    aggressive_dataset_prune: bool,
    keep_latest_ckpt: bool,
) -> None:
    if cleanup_intermediate:
        runtime_dir = final_dir / "runtime_physics"
        if runtime_dir.exists():
            _print(f"[CLEANUP] removing {runtime_dir}")
            shutil.rmtree(runtime_dir, ignore_errors=True)

        checkpoint_json = final_dir / "pdb_checkpoints.json"
        if checkpoint_json.exists():
            _print(f"[CLEANUP] removing {checkpoint_json}")
            checkpoint_json.unlink(missing_ok=True)

        hardneg_csv = pairs_dir / "hard_negative_pairs.csv"
        if hardneg_csv.exists():
            _print(f"[CLEANUP] removing {hardneg_csv}")
            hardneg_csv.unlink(missing_ok=True)

    if aggressive_dataset_prune:
        for p in [
            final_dir / "metadata.parquet",
            final_dir / "contacts.parquet",
            final_dir / "processing_report.json",
            final_dir / "errors.csv",
        ]:
            if p.exists():
                _print(f"[CLEANUP] removing {p}")
                p.unlink(missing_ok=True)
        splits_dir = final_dir / "splits"
        if splits_dir.exists():
            _print(f"[CLEANUP] removing {splits_dir}")
            shutil.rmtree(splits_dir, ignore_errors=True)

        if not keep_latest_ckpt:
            latest_pt = checkpoints_dir / "latest.pt"
            if latest_pt.exists():
                _print(f"[CLEANUP] removing {latest_pt}")
                latest_pt.unlink(missing_ok=True)


def _load_config(path: str | None) -> dict:
    if not path:
        return {}
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Config not found: {p}")
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception as exc:
        raise RuntimeError(f"Failed to parse config json: {p}") from exc


def _build_defaults() -> dict:
    return {
        "project_root": r"C:\Users\User\Desktop\mLab\code\project",
        "input_dir": r"C:\Users\User\Desktop\mLab\code\project\data\pretrain_v1\pdb_complexes",
        "final_dir": r"C:\Users\User\Desktop\mLab\code\project\data\pretrain_v2\gold_v2_final",
        "clean_dir": r"C:\Users\User\Desktop\mLab\code\project\data\pretrain_v2\gold_v2_final_clean",
        "pairs_dir": r"C:\Users\User\Desktop\mLab\code\project\data\pretrain_v2\gold_v2_final\hard_neg",
        "checkpoints_dir": r"C:\Users\User\Desktop\mLab\code\project\data\pretrain_v2\gold_v2_checkpoints",
        "pretrain_v1_ckpt": r"C:\Users\User\Desktop\mLab\code\project\data\pretrain_v1\checkpoints\best.pt",
        "apbs_exe": r"C:\Users\User\Desktop\mLab\code\project\APBS-3.0.0_Windows\bin\apbs.exe",
        "python_exe": sys.executable,
        "seed": 42,
        "cutoff": 5.0,
        "esm2_target_dim": 640,
        "esm2_device": "auto",
        "use_esm2": False,
        "strict_physics": False,
        "use_physics_tools": False,
        "physics_retry_attempts": 2,
        "allow_proxy_on_physics_failure": True,
        "max_proxy_ratio": 1.0,
        "memory_cleanup_every": 20,
        "cuda_empty_cache_every": 20,
        "max_files": 0,
        "preprocess_shards": 1,
        "preprocess_parallel_jobs": 0,
        "progress_every": 25,
        "keep_shard_outputs": False,
        "skip_clean": True,
        "clean_min_contacts": 1,
        "clean_min_interface_residues": 1,
        "clean_min_contact_density": 0.0,
        "clean_min_dna_len": 4,
        "clean_max_dna_len": 512,
        "clean_max_sites_per_dna_chain": 0,
        "clean_use_hardlink": False,
        "max_anchors": 0,
        "max_neg_per_anchor": 5,
        "size_tol": 0.2,
        "contact_tol": 0.3,
        "charge_tol": 0.2,
        "jaccard_max": 0.45,
        "disable_tier3_decoy": False,
        "disable_unordered_pair_dedupe": False,
        "min_neg_binding_score": 0.25,
        "min_hardneg_coverage": 0.85,
        "epochs": 100,
        "batch_size": 8,
        "val_split": 0.1,
        "lr": 1e-4,
        "weight_decay": 0.01,
        "warmup_ratio": 0.01,
        "warmup_steps": 0,
        "min_lr_ratio": 0.1,
        "margin_start": 0.08,
        "margin_end": 0.25,
        "margin_warm_epochs": 25,
        "lambda_rank": 1.0,
        "lambda_aff": 0.35,
        "lambda_aff_rank": 0.5,
        "aff_margin": 0.03,
        "lambda_seq_map": 0.25,
        "seq_map_temp": 0.07,
        "seq_map_dim": 128,
        "lambda_struct": 0.15,
        "struct_head_hidden_dim": 128,
        "rank_loss": "softplus",
        "hardness_weight": 0.6,
        "hardness_warm_epochs": 20,
        "neg_target_alpha": 0.25,
        "neg_target_max": 0.4,
        "margin_adapt_by_hardness": 0.5,
        "margin_floor_ratio": 0.35,
        "esm_proj_dim": 64,
        "esm_gate_init": 0.1,
        "esm_gate_max": 0.25,
        "head_dropout": 0.15,
        "dna_emb_dim": 16,
        "dna_hidden_dim": 32,
        "dna_fold_proj_dim": 16,
        "model_hidden_dim": 256,
        "model_gnn_layers": 4,
        "model_gnn_heads": 4,
        "model_decoder_layers": 4,
        "model_nhead": 4,
        "model_dim_feedforward": 1024,
        "equivariant_backbone": False,
        "equiv_coord_weight": 1.0,
        "disable_folding_features": False,
        "lock_feature_scale": 1.0,
        "esm_feature_scale": 0.35,
        "label_smoothing": 0.02,
        "freeze_encoder_epochs": 1,
        "grad_accum_steps": 2,
        "max_grad_norm": 1.0,
        "num_workers": 20,
        "prefetch_factor": 4,
        "augment": False,
        "aug_lock_noise_std": 0.01,
        "aug_esm_dropout": 0.05,
        "aug_edge_dropout": 0.03,
        "aug_so3_rotate_prob": 0.5,
        "aug_so3_cutoff": 10.0,
        "clear_cuda_cache_every": 1,
        "group_split": False,
        "weighted_sampler": False,
        "sampler_base_weight": 1.0,
        "sampler_score_alpha": 1.5,
        "type_boost_strict": 1.5,
        "type_boost_relaxed": 1.2,
        "type_boost_decoy": 1.0,
        "disable_same_key_for_pos_neg": False,
        "max_pairs": 0,
        "early_stop_patience": 20,
        "early_stop_min_delta": 1e-4,
        "early_stop_start": 10,
        "selection_metric": "val_loss_ref",
        "metric_min_delta": 1e-4,
        "log_interval": 200,
        "disable_tqdm": False,
        "force_cpu": False,
        "use_amp": False,
        "resume": False,
        "cleanup_intermediate": False,
        "aggressive_dataset_prune": False,
        "keep_latest_ckpt": False,
    }


def _apply_config(defaults: dict, config: dict, overrides: dict) -> argparse.Namespace:
    merged = dict(defaults)
    merged.update(config or {})
    merged.update(overrides or {})
    return argparse.Namespace(**merged)


def main() -> None:
    config_parser = argparse.ArgumentParser(add_help=False)
    config_parser.add_argument("--config", default="", help="JSON config file to override defaults.")
    cfg_ns, remaining = config_parser.parse_known_args()
    defaults = _build_defaults()
    cfg = _load_config(cfg_ns.config)

    parser = argparse.ArgumentParser(
        description="Run multitask pretrain pipeline: preprocess -> hard negatives -> train.",
        argument_default=argparse.SUPPRESS,
    )
    parser.add_argument("--config", default=cfg_ns.config, help="JSON config file to override defaults.")
    parser.add_argument("--project_root")
    parser.add_argument("--input_dir")
    parser.add_argument("--final_dir")
    parser.add_argument("--clean_dir")
    parser.add_argument("--pairs_dir")
    parser.add_argument("--checkpoints_dir")
    parser.add_argument("--pretrain_v1_ckpt")
    parser.add_argument("--apbs_exe")
    parser.add_argument("--python_exe")
    parser.add_argument("--seed", type=int)
    parser.add_argument("--cutoff", type=float)
    parser.add_argument("--esm2_target_dim", type=int)
    parser.add_argument("--esm2_device", choices=["auto", "cpu", "cuda"])
    parser.add_argument("--use_esm2", action="store_true")
    parser.add_argument("--strict_physics", action="store_true")
    parser.add_argument("--use_physics_tools", action="store_true")
    parser.add_argument("--physics_retry_attempts", type=int)
    parser.add_argument("--allow_proxy_on_physics_failure", action="store_true")
    parser.add_argument("--disallow_proxy_on_physics_failure", dest="allow_proxy_on_physics_failure", action="store_false")
    parser.add_argument("--max_proxy_ratio", type=float)
    parser.add_argument("--memory_cleanup_every", type=int)
    parser.add_argument("--cuda_empty_cache_every", type=int)
    parser.add_argument("--max_files", type=int)
    parser.add_argument("--preprocess_shards", type=int)
    parser.add_argument("--preprocess_parallel_jobs", type=int)
    parser.add_argument("--progress_every", type=int)
    parser.add_argument("--keep_shard_outputs", action="store_true")
    parser.add_argument("--skip_clean", dest="skip_clean", action="store_true")
    parser.add_argument("--enable_clean", dest="skip_clean", action="store_false")
    parser.add_argument("--clean_min_contacts", type=int)
    parser.add_argument("--clean_min_interface_residues", type=int)
    parser.add_argument("--clean_min_contact_density", type=float)
    parser.add_argument("--clean_min_dna_len", type=int)
    parser.add_argument("--clean_max_dna_len", type=int)
    parser.add_argument("--clean_max_sites_per_dna_chain", type=int)
    parser.add_argument("--clean_use_hardlink", action="store_true")
    parser.add_argument("--max_anchors", type=int)
    parser.add_argument("--max_neg_per_anchor", type=int)
    parser.add_argument("--size_tol", type=float)
    parser.add_argument("--contact_tol", type=float)
    parser.add_argument("--charge_tol", type=float)
    parser.add_argument("--jaccard_max", type=float)
    parser.add_argument("--disable_tier3_decoy", action="store_true")
    parser.add_argument("--disable_unordered_pair_dedupe", action="store_true")
    parser.add_argument("--min_neg_binding_score", type=float)
    parser.add_argument("--min_hardneg_coverage", type=float)
    parser.add_argument("--epochs", type=int)
    parser.add_argument("--batch_size", type=int)
    parser.add_argument("--val_split", type=float)
    parser.add_argument("--lr", type=float)
    parser.add_argument("--weight_decay", type=float)
    parser.add_argument("--warmup_ratio", type=float)
    parser.add_argument("--warmup_steps", type=int)
    parser.add_argument("--min_lr_ratio", type=float)
    parser.add_argument("--margin_start", type=float)
    parser.add_argument("--margin_end", type=float)
    parser.add_argument("--margin_warm_epochs", type=int)
    parser.add_argument("--lambda_rank", type=float)
    parser.add_argument("--lambda_aff", type=float)
    parser.add_argument("--lambda_aff_rank", type=float)
    parser.add_argument("--aff_margin", type=float)
    parser.add_argument("--lambda_seq_map", type=float)
    parser.add_argument("--seq_map_temp", type=float)
    parser.add_argument("--seq_map_dim", type=int)
    parser.add_argument("--lambda_struct", type=float)
    parser.add_argument("--struct_head_hidden_dim", type=int)
    parser.add_argument("--rank_loss", choices=["hinge", "softplus"])
    parser.add_argument("--hardness_weight", type=float)
    parser.add_argument("--hardness_warm_epochs", type=int)
    parser.add_argument("--neg_target_alpha", type=float)
    parser.add_argument("--neg_target_max", type=float)
    parser.add_argument("--margin_adapt_by_hardness", type=float)
    parser.add_argument("--margin_floor_ratio", type=float)
    parser.add_argument("--esm_proj_dim", type=int)
    parser.add_argument("--esm_gate_init", type=float)
    parser.add_argument("--esm_gate_max", type=float)
    parser.add_argument("--head_dropout", type=float)
    parser.add_argument("--dna_emb_dim", type=int)
    parser.add_argument("--dna_hidden_dim", type=int)
    parser.add_argument("--dna_fold_proj_dim", type=int)
    parser.add_argument("--model_hidden_dim", type=int)
    parser.add_argument("--model_gnn_layers", type=int)
    parser.add_argument("--model_gnn_heads", type=int)
    parser.add_argument("--model_decoder_layers", type=int)
    parser.add_argument("--model_nhead", type=int)
    parser.add_argument("--model_dim_feedforward", type=int)
    parser.add_argument("--equivariant_backbone", action="store_true")
    parser.add_argument("--equiv_coord_weight", type=float)
    parser.add_argument("--disable_folding_features", action="store_true")
    parser.add_argument("--lock_feature_scale", type=float)
    parser.add_argument("--esm_feature_scale", type=float)
    parser.add_argument("--label_smoothing", type=float)
    parser.add_argument("--freeze_encoder_epochs", type=int)
    parser.add_argument("--grad_accum_steps", type=int)
    parser.add_argument("--max_grad_norm", type=float)
    parser.add_argument("--num_workers", type=int)
    parser.add_argument("--prefetch_factor", type=int)
    parser.add_argument("--augment", action="store_true")
    parser.add_argument("--aug_lock_noise_std", type=float)
    parser.add_argument("--aug_esm_dropout", type=float)
    parser.add_argument("--aug_edge_dropout", type=float)
    parser.add_argument("--aug_so3_rotate_prob", type=float)
    parser.add_argument("--aug_so3_cutoff", type=float)
    parser.add_argument("--clear_cuda_cache_every", type=int)
    parser.add_argument("--group_split", action="store_true")
    parser.add_argument("--weighted_sampler", action="store_true")
    parser.add_argument("--sampler_base_weight", type=float)
    parser.add_argument("--sampler_score_alpha", type=float)
    parser.add_argument("--type_boost_strict", type=float)
    parser.add_argument("--type_boost_relaxed", type=float)
    parser.add_argument("--type_boost_decoy", type=float)
    parser.add_argument("--disable_same_key_for_pos_neg", action="store_true")
    parser.add_argument("--max_pairs", type=int)
    parser.add_argument("--early_stop_patience", type=int)
    parser.add_argument("--early_stop_min_delta", type=float)
    parser.add_argument("--early_stop_start", type=int)
    parser.add_argument("--selection_metric", choices=["val_pair_acc", "val_loss_ref", "val_loss"])
    parser.add_argument("--metric_min_delta", type=float)
    parser.add_argument("--log_interval", type=int)
    parser.add_argument("--disable_tqdm", action="store_true")
    parser.add_argument("--force_cpu", action="store_true")
    parser.add_argument("--use_amp", action="store_true")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--cleanup_intermediate", action="store_true")
    parser.add_argument("--aggressive_dataset_prune", action="store_true")
    parser.add_argument("--keep_latest_ckpt", action="store_true")

    parsed = parser.parse_args(remaining)
    overrides = vars(parsed)
    args = _apply_config(defaults, cfg, overrides)

    project_root = Path(args.project_root).resolve()
    input_dir = Path(args.input_dir).resolve()
    final_dir = Path(args.final_dir).resolve()
    clean_dir = Path(args.clean_dir).resolve()
    pairs_dir = Path(args.pairs_dir).resolve()
    checkpoints_dir = Path(args.checkpoints_dir).resolve()
    pretrain_v1_ckpt = Path(args.pretrain_v1_ckpt).resolve()

    if not input_dir.exists():
        raise FileNotFoundError(f"Input directory not found: {input_dir}")
    if not pretrain_v1_ckpt.exists():
        raise FileNotFoundError(f"pretrain_v1 checkpoint not found: {pretrain_v1_ckpt}")

    final_dir.mkdir(parents=True, exist_ok=True)
    if not args.skip_clean:
        clean_dir.mkdir(parents=True, exist_ok=True)
    pairs_dir.mkdir(parents=True, exist_ok=True)
    checkpoints_dir.mkdir(parents=True, exist_ok=True)

    cif_count = len(list(input_dir.glob("*.cif")))
    _print(f"[INIT] cif_count={cif_count}")
    if cif_count == 0:
        raise RuntimeError("No .cif files found in input_dir.")

    resolved_esm2_device = args.esm2_device
    if resolved_esm2_device == "auto":
        try:
            import torch  # pylint: disable=import-outside-toplevel

            resolved_esm2_device = "cuda" if torch.cuda.is_available() else "cpu"
        except Exception:
            resolved_esm2_device = "cpu"
    _print(f"[INIT] esm2_device={resolved_esm2_device} num_workers={args.num_workers}")

    preprocess_base_cmd = [
        args.python_exe,
        "sandbox/build_lock_feature_dataset.py",
        "--input_dir",
        str(input_dir),
        "--dataset_type",
        "pretrain_v2",
        "--max_files",
        str(args.max_files),
        "--seed",
        str(args.seed),
        "--progress_every",
        str(args.progress_every),
        "--cutoff",
        str(args.cutoff),
        "--esm_fusion_mode",
        "separate",
    ]
    if args.use_esm2:
        preprocess_base_cmd.extend(
            [
                "--esm_backend",
                "fair_esm",
                "--esm2_device",
                resolved_esm2_device,
                "--esm2_target_dim",
                str(args.esm2_target_dim),
            ]
        )
    if args.use_physics_tools:
        preprocess_base_cmd.extend(
            [
                "--use_physics_tools",
                "--apbs_exe",
                args.apbs_exe,
                "--cleanup_runtime_physics",
                "--physics_retry_attempts",
                str(args.physics_retry_attempts),
                "--max_proxy_ratio",
                str(args.max_proxy_ratio),
                "--memory_cleanup_every",
                str(args.memory_cleanup_every),
                "--cuda_empty_cache_every",
                str(args.cuda_empty_cache_every),
            ]
        )
        if args.allow_proxy_on_physics_failure:
            preprocess_base_cmd.append("--allow_proxy_on_physics_failure")
        else:
            preprocess_base_cmd.append("--disallow_proxy_on_physics_failure")
        if args.strict_physics:
            preprocess_base_cmd.append("--strict_physics")
    if args.resume:
        preprocess_base_cmd.append("--resume")

    if int(args.preprocess_shards) <= 1:
        preprocess_cmd = list(preprocess_base_cmd) + ["--output_dir", str(final_dir)]
        _run_command("PREPROCESS", preprocess_cmd, project_root)
    else:
        shard_count = int(args.preprocess_shards)
        jobs = []
        shard_root = final_dir / "_shards"
        shard_root.mkdir(parents=True, exist_ok=True)
        for i in range(shard_count):
            shard_dir = shard_root / f"shard_{i:02d}"
            shard_dir.mkdir(parents=True, exist_ok=True)
            cmd = list(preprocess_base_cmd) + [
                "--output_dir",
                str(shard_dir),
                "--num_shards",
                str(shard_count),
                "--shard_index",
                str(i),
            ]
            jobs.append((f"shard_{i:02d}", cmd))
        workers = int(args.preprocess_parallel_jobs) if int(args.preprocess_parallel_jobs) > 0 else shard_count
        _run_commands_parallel(
            "PREPROCESS",
            jobs,
            project_root,
            workers,
            log_dir=shard_root / "logs",
            progress_root=shard_root,
            heartbeat_sec=45,
        )
        shard_dirs = [shard_root / f"shard_{i:02d}" for i in range(shard_count)]
        _merge_sharded_preprocess_outputs(shard_dirs, final_dir=final_dir, seed=args.seed)
        if not args.keep_shard_outputs:
            shutil.rmtree(shard_root, ignore_errors=True)

    _require_preprocess_outputs(final_dir)

    dataset_root_for_v2 = final_dir
    if not args.skip_clean:
        clean_cmd = [
            args.python_exe,
            "scripts/pipelines/clean_pretrain_v2_dataset.py",
            "--input_dir",
            str(final_dir),
            "--output_dir",
            str(clean_dir),
            "--min_contacts",
            str(args.clean_min_contacts),
            "--min_interface_residues",
            str(args.clean_min_interface_residues),
            "--min_contact_density",
            str(args.clean_min_contact_density),
            "--min_dna_len",
            str(args.clean_min_dna_len),
            "--max_dna_len",
            str(args.clean_max_dna_len),
            "--max_sites_per_dna_chain",
            str(args.clean_max_sites_per_dna_chain),
            "--seed",
            str(args.seed),
        ]
        if args.clean_use_hardlink:
            clean_cmd.append("--use_hardlink")
        if args.resume:
            clean_cmd.append("--resume")
        _run_command("CLEAN", clean_cmd, project_root)
        _require_clean_outputs(clean_dir)
        dataset_root_for_v2 = clean_dir

    _print(f"[INIT] dataset_root_for_v2={dataset_root_for_v2}")

    pair_file = pairs_dir / "hard_negative_pairs.parquet"
    if not (args.resume and pair_file.exists()):
        hardneg_cmd = [
            args.python_exe,
            "sandbox/build_pretrain_hard_negatives.py",
            "--input_dir",
            str(dataset_root_for_v2),
            "--output_dir",
            str(pairs_dir),
            "--raw_cif_dir",
            str(input_dir),
            "--max_anchors",
            str(args.max_anchors),
            "--size_tol",
            str(args.size_tol),
            "--contact_tol",
            str(args.contact_tol),
            "--charge_tol",
            str(args.charge_tol),
            "--jaccard_max",
            str(args.jaccard_max),
            "--max_neg_per_anchor",
            str(args.max_neg_per_anchor),
            "--min_neg_binding_score",
            str(args.min_neg_binding_score),
        ]
        if args.disable_tier3_decoy:
            hardneg_cmd.append("--disable_tier3_decoy")
        if args.disable_unordered_pair_dedupe:
            hardneg_cmd.append("--disable_unordered_pair_dedupe")
        _run_command("HARDNEG", hardneg_cmd, project_root)
    else:
        _print(f"[HARDNEG] resume skip: found {pair_file}")
    pair_file = _require_pair_outputs(pairs_dir)
    try:
        pair_stats_path = pairs_dir / "hard_negative_stats.json"
        if not pair_stats_path.exists():
            pair_stats_path = pairs_dir / "hard_negative_report.json"
        pair_stats = json.loads(pair_stats_path.read_text(encoding="utf-8"))
        cov = float(pair_stats.get("coverage", 0.0))
        if cov < float(args.min_hardneg_coverage):
            raise RuntimeError(
                f"Hard-negative coverage too low ({cov:.3f} < {args.min_hardneg_coverage:.3f}). "
                f"Relax clean/negative thresholds or enable tier3 decoy."
            )
    except RuntimeError:
        raise
    except Exception as exc:
        _print(f"[WARN] unable to enforce hard-negative coverage check: {exc}")

    train_cmd = [
        args.python_exe,
            "sandbox/train_pretrain_multitask.py",
        "--dataset_root",
        str(dataset_root_for_v2),
        "--pair_file",
        str(pair_file),
        "--output_dir",
        str(checkpoints_dir),
        "--pretrain_v1_ckpt",
        str(pretrain_v1_ckpt),
        "--epochs",
        str(args.epochs),
        "--batch_size",
        str(args.batch_size),
        "--val_split",
        str(args.val_split),
        "--lr",
        str(args.lr),
        "--weight_decay",
        str(args.weight_decay),
        "--warmup_ratio",
        str(args.warmup_ratio),
        "--warmup_steps",
        str(args.warmup_steps),
        "--min_lr_ratio",
        str(args.min_lr_ratio),
        "--margin_start",
        str(args.margin_start),
        "--margin_end",
        str(args.margin_end),
        "--margin_warm_epochs",
        str(args.margin_warm_epochs),
        "--lambda_rank",
        str(args.lambda_rank),
        "--lambda_aff",
        str(args.lambda_aff),
        "--lambda_aff_rank",
        str(args.lambda_aff_rank),
        "--aff_margin",
        str(args.aff_margin),
        "--lambda_seq_map",
        str(args.lambda_seq_map),
        "--seq_map_temp",
        str(args.seq_map_temp),
        "--seq_map_dim",
        str(args.seq_map_dim),
        "--lambda_struct",
        str(args.lambda_struct),
        "--struct_head_hidden_dim",
        str(args.struct_head_hidden_dim),
        "--rank_loss",
        str(args.rank_loss),
        "--hardness_weight",
        str(args.hardness_weight),
        "--hardness_warm_epochs",
        str(args.hardness_warm_epochs),
        "--neg_target_alpha",
        str(args.neg_target_alpha),
        "--neg_target_max",
        str(args.neg_target_max),
        "--margin_adapt_by_hardness",
        str(args.margin_adapt_by_hardness),
        "--margin_floor_ratio",
        str(args.margin_floor_ratio),
        "--esm_proj_dim",
        str(args.esm_proj_dim),
        "--esm_gate_init",
        str(args.esm_gate_init),
        "--esm_gate_max",
        str(args.esm_gate_max),
        "--head_dropout",
        str(args.head_dropout),
        "--dna_emb_dim",
        str(args.dna_emb_dim),
        "--dna_hidden_dim",
        str(args.dna_hidden_dim),
        "--dna_fold_proj_dim",
        str(args.dna_fold_proj_dim),
        "--model_hidden_dim",
        str(args.model_hidden_dim),
        "--model_gnn_layers",
        str(args.model_gnn_layers),
        "--model_gnn_heads",
        str(args.model_gnn_heads),
        "--model_decoder_layers",
        str(args.model_decoder_layers),
        "--model_nhead",
        str(args.model_nhead),
        "--model_dim_feedforward",
        str(args.model_dim_feedforward),
        "--equiv_coord_weight",
        str(args.equiv_coord_weight),
        "--lock_feature_scale",
        str(args.lock_feature_scale),
        "--esm_feature_scale",
        str(args.esm_feature_scale),
        "--label_smoothing",
        str(args.label_smoothing),
        "--freeze_encoder_epochs",
        str(args.freeze_encoder_epochs),
        "--grad_accum_steps",
        str(args.grad_accum_steps),
        "--max_grad_norm",
        str(args.max_grad_norm),
        "--num_workers",
        str(args.num_workers),
        "--prefetch_factor",
        str(args.prefetch_factor),
        "--sampler_base_weight",
        str(args.sampler_base_weight),
        "--sampler_score_alpha",
        str(args.sampler_score_alpha),
        "--type_boost_strict",
        str(args.type_boost_strict),
        "--type_boost_relaxed",
        str(args.type_boost_relaxed),
        "--type_boost_decoy",
        str(args.type_boost_decoy),
        "--max_pairs",
        str(args.max_pairs),
        "--early_stop_patience",
        str(args.early_stop_patience),
        "--early_stop_min_delta",
        str(args.early_stop_min_delta),
        "--early_stop_start",
        str(args.early_stop_start),
        "--selection_metric",
        str(args.selection_metric),
        "--metric_min_delta",
        str(args.metric_min_delta),
        "--log_interval",
        str(args.log_interval),
        "--seed",
        str(args.seed),
        "--clear_cuda_cache_every",
        str(args.clear_cuda_cache_every),
    ]
    if args.augment:
        train_cmd.append("--augment")
        train_cmd.extend(
            [
                "--aug_lock_noise_std",
                str(args.aug_lock_noise_std),
                "--aug_esm_dropout",
                str(args.aug_esm_dropout),
                "--aug_edge_dropout",
                str(args.aug_edge_dropout),
                "--aug_so3_rotate_prob",
                str(args.aug_so3_rotate_prob),
                "--aug_so3_cutoff",
                str(args.aug_so3_cutoff),
            ]
        )
    if args.force_cpu:
        train_cmd.append("--force_cpu")
    if args.use_amp:
        train_cmd.append("--use_amp")
    if args.disable_tqdm:
        train_cmd.append("--disable_tqdm")
    if args.group_split:
        train_cmd.append("--group_split")
    if args.weighted_sampler:
        train_cmd.append("--weighted_sampler")
    if args.disable_same_key_for_pos_neg:
        train_cmd.append("--disable_same_key_for_pos_neg")
    if args.disable_folding_features:
        train_cmd.append("--disable_folding_features")
    if args.equivariant_backbone:
        train_cmd.append("--equivariant_backbone")
    if args.resume:
        train_cmd.append("--resume")
    _run_command("TRAIN", train_cmd, project_root)

    best_pt = checkpoints_dir / "best.pt"
    latest_pt = checkpoints_dir / "latest.pt"
    if not best_pt.exists() or not latest_pt.exists():
        raise RuntimeError(f"Training outputs missing. best={best_pt.exists()} latest={latest_pt.exists()}")
    _cleanup_artifacts(
        final_dir=final_dir,
        pairs_dir=pairs_dir,
        checkpoints_dir=checkpoints_dir,
        cleanup_intermediate=args.cleanup_intermediate,
        aggressive_dataset_prune=args.aggressive_dataset_prune,
        keep_latest_ckpt=args.keep_latest_ckpt,
    )
    _print(f"[DONE] v2 pipeline complete. best={best_pt}")


if __name__ == "__main__":
    main()
