#!/usr/bin/env python
from __future__ import annotations

import argparse
import json
import math
import os
import random
import re
import shutil
import subprocess
import sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Tuple

import pandas as pd
import torch


DNA_SET = {"A", "C", "G", "T"}


def _ts() -> str:
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def _log(stage: str, msg: str) -> None:
    print(f"[{_ts()}] [{stage}] {msg}", flush=True)


def _run_command(stage: str, cmd: List[str], workdir: Path, env: Dict[str, str] | None = None) -> None:
    _log(stage, "START")
    _log(stage, "CMD: " + " ".join(cmd))
    p = subprocess.Popen(
        cmd,
        cwd=str(workdir),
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
    code = p.wait()
    if code != 0:
        raise RuntimeError(f"{stage} failed with exit code {code}")
    _log(stage, "DONE")


def _clean_sequence(seq: str, convert_u_to_t: bool) -> Tuple[str, str]:
    if seq is None or (isinstance(seq, float) and pd.isna(seq)):
        return "", "empty_sequence"
    s = re.sub(r"[^A-Za-z]", "", str(seq).upper())
    if convert_u_to_t:
        s = s.replace("U", "T")
    if not s:
        return "", "empty_sequence"
    bad = sorted({c for c in s if c not in DNA_SET})
    if bad:
        return "", f"non_dna_tokens:{','.join(bad)}"
    return s, ""


def _safe_float(x, default=0.0) -> float:
    try:
        if pd.isna(x):
            return float(default)
        return float(x)
    except Exception:
        return float(default)


def _load_af3_confidence_map(af3_dir: Path) -> Dict[str, Dict[str, float]]:
    out: Dict[str, Dict[str, float]] = {}
    for cif in sorted(af3_dir.glob("*.cif")):
        pdb_id = cif.stem.upper()
        conf = cif.with_name(cif.stem + "_confidences.json")
        row = {
            "iptm": 0.5,
            "ptm": 0.5,
            "ranking_score": 0.5,
            "status": "missing_confidence_json",
        }
        if conf.exists():
            try:
                payload = json.loads(conf.read_text(encoding="utf-8"))
                row = {
                    "iptm": _safe_float(payload.get("iptm", 0.5), 0.5),
                    "ptm": _safe_float(payload.get("ptm", 0.5), 0.5),
                    "ranking_score": _safe_float(payload.get("ranking_score", 0.5), 0.5),
                    "status": "success",
                }
            except Exception:
                row["status"] = "bad_confidence_json"
        out[pdb_id] = row
    return out


def _select_base_rows(
    base_meta: pd.DataFrame,
    conf_map: Dict[str, Dict[str, float]],
    top_sites_per_complex: int,
    max_models_per_uniprot: int,
) -> Dict[str, List[dict]]:
    df = base_meta.copy()
    df["uniprot_id"] = df["pdb_id"].astype(str).str.split("_").str[0].str.upper()

    # Pick top-N site patches per complex by contact evidence.
    df = df.sort_values(
        by=["pdb_id", "num_contacts", "interface_residue_count", "contact_density_per_nt"],
        ascending=[True, False, False, False],
    )
    df = df.groupby("pdb_id", as_index=False).head(max(1, int(top_sites_per_complex)))

    by_uni: Dict[str, List[dict]] = defaultdict(list)
    for _, r in df.iterrows():
        pdb_id = str(r["pdb_id"]).upper()
        conf = conf_map.get(pdb_id, {"iptm": 0.5, "ranking_score": 0.5, "ptm": 0.5, "status": "missing"})
        score = (
            0.45 * _safe_float(conf.get("iptm", 0.5), 0.5)
            + 0.35 * _safe_float(conf.get("ranking_score", 0.5), 0.5)
            + 0.10 * _safe_float(conf.get("ptm", 0.5), 0.5)
            + 0.10 * min(1.0, _safe_float(r.get("contact_density_per_nt", 0.0), 0.0))
        )
        d = r.to_dict()
        d["iptm"] = _safe_float(conf.get("iptm", 0.5), 0.5)
        d["ptm"] = _safe_float(conf.get("ptm", 0.5), 0.5)
        d["ranking_score"] = _safe_float(conf.get("ranking_score", 0.5), 0.5)
        d["af3_status"] = str(conf.get("status", "unknown"))
        d["model_score"] = score
        by_uni[str(d["uniprot_id"]).upper()].append(d)

    trimmed: Dict[str, List[dict]] = {}
    for uni, rows in by_uni.items():
        rows = sorted(rows, key=lambda x: x.get("model_score", 0.0), reverse=True)
        keep: List[dict] = []
        used_pdb = set()
        for r in rows:
            pid = str(r["pdb_id"]).upper()
            if pid in used_pdb:
                continue
            keep.append(r)
            used_pdb.add(pid)
            if len(keep) >= max(1, int(max_models_per_uniprot)):
                break
        trimmed[uni] = keep
    return trimmed


def _normalize_source_tag(v: str) -> str:
    s = str(v or "").strip().lower()
    if not s:
        return "UNKNOWN"
    if "rcsb" in s or "pdb" in s:
        return "RCSB"
    if "utexas" in s:
        return "UTEXAS"
    if "aptadb" in s:
        return "APTADB"
    if "aptagen" in s:
        return "APTAGEN"
    if "literature" in s or "paper" in s or "pubmed" in s:
        return "LITERATURE"
    return s.upper()[:32]


def _safe_kd_log10(kd_nm: float) -> float:
    return math.log10(max(float(kd_nm), 1e-3))


def _assign_evidence_tier(source_group: str, structure_origin: str, iptm: float, kd_nm: float) -> str:
    kd_ok = bool(pd.notna(kd_nm) and float(kd_nm) > 0.0)
    o = str(structure_origin).upper()
    # Principle:
    # - RCSB structure = highest structural trust, but usually no Kd.
    # - Literature + AF3 = good affinity supervision (Kd), weaker site-level trust.
    if o == "RCSB":
        return "A_STRUCT_NO_KD" if not kd_ok else "A_STRUCT_WITH_KD"
    if o == "AF3":
        if kd_ok and iptm >= 0.75:
            return "B_KD_ONLY_AF3_HIGH"
        if kd_ok and iptm >= 0.60:
            return "C_KD_ONLY_AF3_MED"
        if kd_ok:
            return "D_KD_ONLY_AF3_LOW"
        return "E_AF3_NO_KD"
    return "Z_OTHER"


def _compute_sample_weights(source_group: str, structure_origin: str, iptm: float, ranking: float, kd_nm: float) -> Tuple[float, float]:
    # cls_weight: trust structural supervision (site geometry)
    # kd_weight: trust affinity supervision (wet-lab assay)
    # Requested principle:
    # 1) RCSB: structure is strongest signal, kd missing -> kd_weight=0
    # 2) Literature+AF3: Kd is strong signal, structure should be down-weighted
    iptm_c = max(0.05, min(1.0, float(iptm if pd.notna(iptm) else 0.5)))
    ranking_c = max(0.05, min(1.0, float(ranking if pd.notna(ranking) else 0.5)))
    struct_conf = 0.65 * iptm_c + 0.35 * ranking_c

    if str(structure_origin).upper() == "RCSB":
        cls_w = 1.50
    elif str(structure_origin).upper() == "AF3":
        # User requirement: AF3 complex should not provide site supervision.
        cls_w = 0.0
    else:
        cls_w = 0.70

    kd_ok = bool(pd.notna(kd_nm) and float(kd_nm) > 0.0)
    if not kd_ok:
        return float(cls_w), 0.0

    src = str(source_group).upper()
    if src in {"UTEXAS", "APTADB", "LITERATURE", "APTAGEN"}:
        assay_w = 1.20
    elif src in {"RCSB", "PDB"}:
        assay_w = 0.95
    else:
        assay_w = 0.85
    return float(cls_w), float(assay_w)


def _normalize_graph_features(g: dict, lock_feature_dim: int, target_feature_dim: int) -> dict:
    if lock_feature_dim < 0:
        raise ValueError("lock_feature_dim must be >= 0")
    if target_feature_dim <= 0:
        raise ValueError("target_feature_dim must be > 0")
    esm_dim = max(0, int(target_feature_dim) - int(lock_feature_dim))
    target_dim = int(target_feature_dim)
    x_lock = g.get("x_lock")
    x_esm = g.get("x_esm")

    if isinstance(x_lock, torch.Tensor) and isinstance(x_esm, torch.Tensor):
        if x_lock.dim() != 2:
            raise ValueError("x_lock tensor must be 2D")
        if x_esm.dim() != 2:
            raise ValueError("x_esm tensor must be 2D")
        n = x_lock.shape[0]
        if x_esm.shape[0] != n:
            raise ValueError("x_lock/x_esm node mismatch")
        if x_lock.shape[1] < lock_feature_dim:
            x_lock = torch.cat([x_lock, torch.zeros((n, lock_feature_dim - x_lock.shape[1]), dtype=x_lock.dtype)], dim=1)
        else:
            x_lock = x_lock[:, :lock_feature_dim]
        if esm_dim > 0 and x_esm.shape[1] < esm_dim:
            x_esm = torch.cat([x_esm, torch.zeros((n, esm_dim - x_esm.shape[1]), dtype=x_esm.dtype)], dim=1)
        else:
            x_esm = x_esm[:, :esm_dim]
        x = torch.cat([x_lock, x_esm], dim=1) if esm_dim > 0 else x_lock
    else:
        x = g["x"]
        if x.dim() != 2:
            raise ValueError("x tensor must be 2D")
        n = x.shape[0]
        if x.shape[1] < target_dim:
            x = torch.cat([x, torch.zeros((n, target_dim - x.shape[1]), dtype=x.dtype)], dim=1)
        else:
            x = x[:, :target_dim]

    out = {
        "x": x,
        "pos": g["pos"],
        "edge_index": g.get("edge_index"),
    }
    return out


def _safe_token(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_]+", "X", s)


def _model_tag_from_pdb_id(pdb_id: str) -> str:
    parts = str(pdb_id).split("_")
    if len(parts) >= 2:
        return _safe_token(parts[1].lower())
    return "m0"


def _make_splits(sample_ids: List[str], seed: int, val_ratio: float, test_ratio: float) -> Tuple[List[str], List[str], List[str]]:
    by_uni: Dict[str, List[str]] = defaultdict(list)
    for sid in sample_ids:
        uni = sid.split("_")[0]
        by_uni[uni].append(sid)
    proteins = sorted(by_uni.keys())
    rng = random.Random(seed)
    rng.shuffle(proteins)

    n = len(proteins)
    n_test = max(1, int(round(n * test_ratio))) if n >= 3 else 1
    n_val = max(1, int(round(n * val_ratio))) if n >= 3 else 1
    if n_test + n_val >= n:
        n_test = max(1, n // 5)
        n_val = max(1, n // 5)
    test_p = set(proteins[:n_test])
    val_p = set(proteins[n_test : n_test + n_val])
    train_p = set(proteins) - test_p - val_p
    if not train_p:
        train_p = set(proteins) - test_p

    train_ids, val_ids, test_ids = [], [], []
    for uni, sids in by_uni.items():
        if uni in test_p:
            test_ids.extend(sids)
        elif uni in val_p:
            val_ids.extend(sids)
        else:
            train_ids.extend(sids)
    return sorted(train_ids), sorted(val_ids), sorted(test_ids)


def main() -> None:
    ap = argparse.ArgumentParser(description="Build finetune dataset from sandbox af3_complexes + aptamers.csv")
    ap.add_argument("--af3_dir", default="sandbox/af3_complexes")
    ap.add_argument("--rcsb_dir", default="sandbox/rcsb_complexes")
    ap.add_argument("--aptamer_csv", default="sandbox/aptamers.csv")
    ap.add_argument("--output_root", default="data/finetune/sandbox_bootstrap")
    ap.add_argument("--base_cache_dir", default="")
    ap.add_argument("--top_sites_per_complex", type=int, default=1)
    ap.add_argument("--rcsb_top_sites_per_pdb", type=int, default=3)
    ap.add_argument("--max_models_per_uniprot", type=int, default=2)
    ap.add_argument("--min_len", type=int, default=15)
    ap.add_argument("--max_len", type=int, default=120)
    ap.add_argument("--max_rows", type=int, default=0, help="0 means all rows.")
    ap.add_argument("--cutoff", type=float, default=5.0)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--val_ratio", type=float, default=0.15)
    ap.add_argument("--test_ratio", type=float, default=0.15)
    ap.add_argument("--convert_u_to_t", action="store_true")
    ap.add_argument("--use_esm2", action="store_true")
    ap.add_argument("--esm_backend", default="fair_esm", choices=["fair_esm", "transformers", "precomputed"])
    ap.add_argument("--esm2_device", default="cuda", choices=["cuda", "cpu"])
    ap.add_argument("--esm2_target_dim", type=int, default=640)
    ap.add_argument("--lock_feature_dim", type=int, default=29)
    ap.add_argument("--target_feature_dim", type=int, default=93)
    ap.add_argument("--skip_base_build", action="store_true")
    ap.add_argument("--use_rcsb_base", action="store_true", help="Also build/use RCSB real-complex lock library.")
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--cleanup_base", action="store_true", help="Delete base_lock after final dataset is ready.")
    args = ap.parse_args()

    random.seed(args.seed)
    project_root = Path(__file__).resolve().parents[2]

    af3_dir = (project_root / args.af3_dir).resolve() if not Path(args.af3_dir).is_absolute() else Path(args.af3_dir)
    rcsb_dir = (project_root / args.rcsb_dir).resolve() if not Path(args.rcsb_dir).is_absolute() else Path(args.rcsb_dir)
    aptamer_csv = (project_root / args.aptamer_csv).resolve() if not Path(args.aptamer_csv).is_absolute() else Path(args.aptamer_csv)
    output_root = (project_root / args.output_root).resolve() if not Path(args.output_root).is_absolute() else Path(args.output_root)
    base_cache_dir = Path(args.base_cache_dir).resolve() if args.base_cache_dir else output_root / "base_lock"
    base_cache_af3 = base_cache_dir / "af3"
    base_cache_rcsb = base_cache_dir / "rcsb"

    final_graph_dir = output_root / "final_graphs"
    hard_neg_dir = output_root / "hard_negatives"
    split_dir = output_root / "splits"
    output_root.mkdir(parents=True, exist_ok=True)
    final_graph_dir.mkdir(parents=True, exist_ok=True)
    hard_neg_dir.mkdir(parents=True, exist_ok=True)
    split_dir.mkdir(parents=True, exist_ok=True)

    if not af3_dir.exists():
        raise FileNotFoundError(f"af3_dir not found: {af3_dir}")
    if args.use_rcsb_base and (not rcsb_dir.exists()):
        raise FileNotFoundError(f"rcsb_dir not found: {rcsb_dir}")
    if not aptamer_csv.exists():
        raise FileNotFoundError(f"aptamer_csv not found: {aptamer_csv}")

    # Step 1: build base lock graphs.
    target_esm_dim = max(0, int(args.target_feature_dim) - int(args.lock_feature_dim))
    build_script = project_root / "sandbox" / "build_lock_feature_dataset.py"
    if not build_script.exists():
        raise FileNotFoundError(f"missing required script: {build_script}")

    def _build_base(input_dir: Path, out_dir: Path, stage: str) -> Tuple[Path, Path]:
        meta_path = out_dir / "metadata.parquet"
        graph_dir = out_dir / "graphs"
        if (not args.skip_base_build) and (not (args.resume and meta_path.exists() and graph_dir.exists())):
            cmd = [
                sys.executable,
                str(build_script),
                "--input_dir",
                str(input_dir),
                "--output_dir",
                str(out_dir),
                "--dataset_type",
                "finetune_v2",
                "--max_files",
                "0",
                "--seed",
                str(args.seed),
                "--cutoff",
                str(args.cutoff),
                "--esm_fusion_mode",
                "concat",
                "--cleanup_runtime_physics",
            ]
            if args.use_esm2:
                cmd.extend(
                    [
                        "--use_esm2",
                        "--esm_backend",
                        args.esm_backend,
                        "--esm2_device",
                        args.esm2_device,
                        "--esm2_target_dim",
                        str(target_esm_dim if target_esm_dim > 0 else args.esm2_target_dim),
                    ]
                )
            env = os.environ.copy()
            env["KMP_DUPLICATE_LIB_OK"] = "TRUE"
            _run_command(stage, cmd, project_root, env=env)
        else:
            _log(stage, "SKIP (resume/skip_base_build enabled)")
        # Backward compatibility: old layout put metadata/graphs directly in base_cache_dir.
        if (not meta_path.exists()) and (out_dir == base_cache_af3):
            legacy_meta = base_cache_dir / "metadata.parquet"
            legacy_graph = base_cache_dir / "graphs"
            if legacy_meta.exists() and legacy_graph.exists():
                _log(stage, f"using legacy base cache layout: {base_cache_dir}")
                return legacy_meta, legacy_graph
        if not meta_path.exists():
            raise FileNotFoundError(f"{stage} metadata not found: {meta_path}")
        if not graph_dir.exists():
            raise FileNotFoundError(f"{stage} graph dir not found: {graph_dir}")
        return meta_path, graph_dir

    af3_meta_path, af3_graph_dir = _build_base(af3_dir, base_cache_af3, "BASE_BUILD_AF3")
    rcsb_meta_path, rcsb_graph_dir = None, None
    if args.use_rcsb_base:
        rcsb_meta_path, rcsb_graph_dir = _build_base(rcsb_dir, base_cache_rcsb, "BASE_BUILD_RCSB")

    # Step 2: data audit and mapping.
    df_apt = pd.read_csv(aptamer_csv).copy()
    required_cols = {"sequence", "kd_nm", "uniprot_id", "target_name", "source"}
    miss = sorted(list(required_cols - set(df_apt.columns)))
    if miss:
        raise RuntimeError(f"aptamer_csv missing required columns: {miss}")
    if args.max_rows > 0:
        df_apt = df_apt.head(args.max_rows).copy()

    df_apt["row_index"] = list(range(len(df_apt)))
    df_apt["uniprot_id"] = df_apt["uniprot_id"].astype(str).str.upper()
    df_apt["kd_nm"] = pd.to_numeric(df_apt["kd_nm"], errors="coerce")

    errors: List[Dict] = []
    clean_rows = []
    for _, r in df_apt.iterrows():
        seq, seq_err = _clean_sequence(r["sequence"], convert_u_to_t=bool(args.convert_u_to_t))
        if seq_err:
            errors.append({"row_index": int(r["row_index"]), "stage": "sequence", "error": seq_err})
            continue
        if len(seq) < args.min_len or len(seq) > args.max_len:
            errors.append(
                {
                    "row_index": int(r["row_index"]),
                    "stage": "sequence",
                    "error": f"length_out_of_range:{len(seq)}",
                }
            )
            continue
        kd = pd.to_numeric(r["kd_nm"], errors="coerce")
        rr = r.to_dict()
        rr["dna_sequence"] = seq
        rr["kd_nm"] = float(kd) if pd.notna(kd) else float("nan")
        clean_rows.append(rr)
    df_clean = pd.DataFrame(clean_rows)
    _log("AUDIT", f"aptamers_raw={len(df_apt)} clean={len(df_clean)}")

    base_meta = pd.read_parquet(af3_meta_path).copy()
    conf_map = _load_af3_confidence_map(af3_dir)
    by_uni = _select_base_rows(
        base_meta=base_meta,
        conf_map=conf_map,
        top_sites_per_complex=args.top_sites_per_complex,
        max_models_per_uniprot=args.max_models_per_uniprot,
    )
    _log("AUDIT", f"base_models_uniprot={len(by_uni)}")

    by_rcsb_pdb: Dict[str, List[dict]] = {}
    base_meta_r: pd.DataFrame | None = None
    if args.use_rcsb_base and rcsb_meta_path is not None:
        base_meta_r = pd.read_parquet(rcsb_meta_path).copy()
        # RCSB does not have AF3 confidence json; assign high structural confidence.
        base_meta_r = base_meta_r.sort_values(
            by=["pdb_id", "num_contacts", "interface_residue_count", "contact_density_per_nt"],
            ascending=[True, False, False, False],
        )
        base_meta_r = base_meta_r.groupby("pdb_id", as_index=False).head(max(1, int(args.rcsb_top_sites_per_pdb)))
        for _, rr in base_meta_r.iterrows():
            pid = str(rr["pdb_id"]).upper()
            d = rr.to_dict()
            d["iptm"] = 1.0
            d["ptm"] = 1.0
            d["ranking_score"] = 1.0
            d["af3_status"] = "rcsb_exp"
            by_rcsb_pdb.setdefault(pid, []).append(d)
        _log("AUDIT", f"base_models_rcsb_pdb={len(by_rcsb_pdb)}")

    # Step 3: emit finetune graphs + metadata.
    rows_out: List[Dict] = []
    sample_to_graph: Dict[str, Path] = {}
    for _, r in df_clean.iterrows():
        uni = str(r["uniprot_id"]).upper()
        src_group = _normalize_source_tag(r.get("source", ""))
        candidates = list(by_uni.get(uni, []))
        # Optional RCSB mapping by recommended PDB id from literature row.
        rec_pdb = str(r.get("recommended_pdb", "")).strip().upper()
        if rec_pdb and args.use_rcsb_base and rec_pdb in by_rcsb_pdb:
            candidates = list(by_rcsb_pdb[rec_pdb]) + candidates

        if not candidates:
            errors.append({"row_index": int(r["row_index"]), "stage": "mapping", "error": "no_af3_model_for_uniprot"})
            continue

        for mi, c in enumerate(candidates):
            src_sid = str(c["sample_id"])
            is_rcsb_candidate = str(c.get("af3_status", "")).lower().startswith("rcsb")
            src_graph_root = rcsb_graph_dir if is_rcsb_candidate else af3_graph_dir
            if src_graph_root is None:
                continue
            src_pt = src_graph_root / f"{src_sid}.pt"
            if not src_pt.exists():
                errors.append({"row_index": int(r["row_index"]), "stage": "graph", "error": f"missing_base_graph:{src_pt.name}"})
                continue

            model_tag = _model_tag_from_pdb_id(str(c["pdb_id"]))
            sid = _safe_token(f"{uni}_{model_tag}_r{int(r['row_index']):04d}_m{mi}")
            dst_pt = final_graph_dir / f"{sid}_interface.pt"

            g = torch.load(src_pt, map_location="cpu", weights_only=False)
            g_norm = _normalize_graph_features(
                g,
                lock_feature_dim=int(args.lock_feature_dim),
                target_feature_dim=int(args.target_feature_dim),
            )
            g_norm["sample_id"] = sid
            g_norm["source_pdb_id"] = str(c["pdb_id"])
            g_norm["source_site_id"] = str(c.get("site_id", "S1"))
            torch.save(g_norm, dst_pt)

            sample_to_graph[sid] = dst_pt
            kd_nm = pd.to_numeric(r.get("kd_nm"), errors="coerce")
            iptm = float(c.get("iptm", 0.5))
            ranking_score = float(c.get("ranking_score", 0.5))
            structure_origin = "RCSB" if is_rcsb_candidate else "AF3"
            evidence_tier = _assign_evidence_tier(
                source_group=src_group,
                structure_origin=structure_origin,
                iptm=iptm,
                kd_nm=kd_nm,
            )
            sample_weight_cls, sample_weight_kd = _compute_sample_weights(
                source_group=src_group,
                structure_origin=structure_origin,
                iptm=iptm,
                ranking=ranking_score,
                kd_nm=kd_nm,
            )
            rows_out.append(
                {
                    "sample_id": sid,
                    "uniprot_id": uni,
                    "source_pdb_id": str(c["pdb_id"]),
                    "source_site_id": str(c.get("site_id", "S1")),
                    "source_graph_id": src_sid,
                    "interface_pdb": f"{str(c['pdb_id']).lower()}.cif",
                    "dna_sequence": str(r["dna_sequence"]),
                    "kd_nm": float(kd_nm) if pd.notna(kd_nm) else float("nan"),
                    "kd_log10_nm": _safe_kd_log10(kd_nm) if pd.notna(kd_nm) and float(kd_nm) > 0.0 else float("nan"),
                    "kd_available": 1 if (pd.notna(kd_nm) and float(kd_nm) > 0.0) else 0,
                    "iptm": iptm,
                    "ptm": float(c.get("ptm", 0.5)),
                    "ranking_score": ranking_score,
                    "status": str(c.get("af3_status", "unknown")),
                    "target_name": str(r.get("target_name", "")),
                    "source": str(r.get("source", "")),
                    "source_group": src_group,
                    "structure_origin": structure_origin,
                    "evidence_tier": evidence_tier,
                    "sample_weight_cls": sample_weight_cls,
                    "sample_weight_kd": sample_weight_kd,
                    "priority": _safe_float(r.get("priority", 0.0), 0.0),
                }
            )

    if not rows_out:
        pd.DataFrame(errors).to_csv(output_root / "errors.csv", index=False, encoding="utf-8")
        raise RuntimeError("No finetune samples generated. See errors.csv")

    # Step 3b: enforce RCSB strong-structure supervision rows.
    # These rows contribute to structure-specific learning even when no Kd is available.
    if args.use_rcsb_base and (base_meta_r is not None) and (rcsb_graph_dir is not None):
        added_rcsb = 0
        for _, rr in base_meta_r.iterrows():
            src_sid = str(rr["sample_id"])
            src_pt = rcsb_graph_dir / f"{src_sid}.pt"
            if not src_pt.exists():
                continue
            pdb_id = str(rr.get("pdb_id", "RCSB")).upper()
            sid = _safe_token(f"RCSB_{src_sid}")
            dst_pt = final_graph_dir / f"{sid}_interface.pt"
            if dst_pt.exists():
                continue

            g = torch.load(src_pt, map_location="cpu", weights_only=False)
            g_norm = _normalize_graph_features(
                g,
                lock_feature_dim=int(args.lock_feature_dim),
                target_feature_dim=int(args.target_feature_dim),
            )
            g_norm["sample_id"] = sid
            g_norm["source_pdb_id"] = pdb_id
            g_norm["source_site_id"] = str(rr.get("site_id", "S1"))
            torch.save(g_norm, dst_pt)
            sample_to_graph[sid] = dst_pt

            seq_raw = str(rr.get("dna_sequence", ""))
            seq, seq_err = _clean_sequence(seq_raw, convert_u_to_t=bool(args.convert_u_to_t))
            if seq_err:
                errors.append({"sample_id": sid, "stage": "rcsb_sequence", "error": seq_err})
                continue
            if len(seq) < args.min_len or len(seq) > args.max_len:
                errors.append(
                    {
                        "sample_id": sid,
                        "stage": "rcsb_sequence",
                        "error": f"length_out_of_range:{len(seq)}",
                    }
                )
                continue
            cls_w, kd_w = _compute_sample_weights(
                source_group="RCSB",
                structure_origin="RCSB",
                iptm=1.0,
                ranking=1.0,
                kd_nm=float("nan"),
            )
            rows_out.append(
                {
                    "sample_id": sid,
                    "uniprot_id": pdb_id,  # group id for split/contrastive sampling
                    "source_pdb_id": pdb_id,
                    "source_site_id": str(rr.get("site_id", "S1")),
                    "source_graph_id": src_sid,
                    "interface_pdb": f"{pdb_id.lower()}.cif",
                    "dna_sequence": seq,
                    "kd_nm": float("nan"),
                    "kd_log10_nm": float("nan"),
                    "kd_available": 0,
                    "iptm": 1.0,
                    "ptm": 1.0,
                    "ranking_score": 1.0,
                    "status": "rcsb_exp",
                    "target_name": pdb_id,
                    "source": "RCSB",
                    "source_group": "RCSB",
                    "structure_origin": "RCSB",
                    "evidence_tier": _assign_evidence_tier("RCSB", "RCSB", 1.0, float("nan")),
                    "sample_weight_cls": cls_w,
                    "sample_weight_kd": kd_w,
                    "priority": 1.0,
                }
            )
            added_rcsb += 1
        _log("BUILD", f"added_rcsb_structure_supervision={added_rcsb}")

    df_out = pd.DataFrame(rows_out).drop_duplicates(subset=["sample_id"]).reset_index(drop=True)
    df_out.to_csv(output_root / "finetune_metadata.csv", index=False, encoding="utf-8")
    # Remove orphan graph files not present in deduplicated metadata.
    keep_ids = set(df_out["sample_id"].astype(str).tolist())
    removed_orphans = 0
    for pt in final_graph_dir.glob("*_interface.pt"):
        sid = pt.stem.replace("_interface", "")
        if sid not in keep_ids:
            try:
                pt.unlink()
                removed_orphans += 1
            except Exception:
                pass
    if removed_orphans > 0:
        _log("BUILD", f"removed_orphan_graphs={removed_orphans}")
    _log("BUILD", f"samples={len(df_out)} unique_uniprot={df_out['uniprot_id'].nunique()}")

    # Step 4: hard negatives.
    # Rule:
    # - RCSB anchors: use site-level negatives (same-protein off-site preferred).
    # - AF3/literature anchors (Kd-only): attach a fallback negative to satisfy pair dataloader,
    #   but cls_weight=0 ensures no site-contrastive supervision from AF3 geometry.
    by_uni_samples: Dict[str, List[str]] = defaultdict(list)
    by_sid_uni: Dict[str, str] = {}
    by_sid_site: Dict[str, str] = {}
    by_sid_origin: Dict[str, str] = {}
    for _, rr in df_out.iterrows():
        sid = str(rr["sample_id"])
        uni = str(rr["uniprot_id"])
        by_uni_samples[uni].append(sid)
        by_sid_uni[sid] = uni
        by_sid_site[sid] = str(rr.get("source_site_id", "S1"))
        by_sid_origin[sid] = str(rr.get("structure_origin", "AF3")).upper()

    hard_rows = []
    rng = random.Random(args.seed)
    all_sids = df_out["sample_id"].astype(str).tolist()
    rcsb_sids = [sid for sid in all_sids if by_sid_origin.get(sid, "") == "RCSB"]
    for sid in all_sids:
        uni = by_sid_uni[sid]
        site = by_sid_site.get(sid, "S1")
        origin = by_sid_origin.get(sid, "AF3")
        # For site supervision, trust only RCSB anchors.
        if origin == "RCSB":
            same_uni_pool = [
                x for x in by_uni_samples.get(uni, [])
                if x != sid and by_sid_site.get(x, "") != site and by_sid_origin.get(x, "") == "RCSB"
            ]
            off_target_pool = [x for x in rcsb_sids if by_sid_uni.get(x, "") != uni]
        else:
            same_uni_pool = []
            off_target_pool = list(rcsb_sids)

        neg_sid = None
        neg_type = ""
        if same_uni_pool:
            neg_sid = rng.choice(same_uni_pool)
            neg_type = "intra_protein_off_site"
        elif off_target_pool:
            neg_sid = rng.choice(off_target_pool)
            neg_type = "off_target_protein_rcsb"
        else:
            errors.append({"sample_id": sid, "stage": "negative", "error": "no_negative_pool"})
            continue

        neg_src_pt = sample_to_graph[neg_sid]
        neg_dst_pt = hard_neg_dir / f"{sid}_neg_0.pt"
        gneg = torch.load(neg_src_pt, map_location="cpu", weights_only=False)
        torch.save({"x": gneg["x"], "pos": gneg["pos"]}, neg_dst_pt)
        hard_rows.append(
            {
                "sample_id": sid,
                "neg_graphs": str(neg_dst_pt.resolve()),
                "neg_sample_id": neg_sid,
                "neg_type": neg_type,
            }
        )

    df_hard = pd.DataFrame(hard_rows)
    df_hard.to_csv(output_root / "hard_negatives.csv", index=False, encoding="utf-8")
    _log("NEG", f"hard_negative_rows={len(df_hard)}")

    # Step 5: grouped split by protein.
    train_ids, val_ids, test_ids = _make_splits(df_out["sample_id"].tolist(), args.seed, args.val_ratio, args.test_ratio)
    (split_dir / "train.txt").write_text("\n".join(train_ids) + ("\n" if train_ids else ""), encoding="utf-8")
    (split_dir / "val.txt").write_text("\n".join(val_ids) + ("\n" if val_ids else ""), encoding="utf-8")
    (split_dir / "test.txt").write_text("\n".join(test_ids) + ("\n" if test_ids else ""), encoding="utf-8")

    rep = {
        "af3_cif_count": len(list(af3_dir.glob("*.cif"))),
        "rcsb_cif_count": len(list(rcsb_dir.glob("*.cif"))) if args.use_rcsb_base and rcsb_dir.exists() else 0,
        "aptamer_raw_rows": int(len(df_apt)),
        "aptamer_clean_rows": int(len(df_clean)),
        "matched_uniprot_count": int(df_out["uniprot_id"].nunique()),
        "sample_count": int(len(df_out)),
        "hard_negative_count": int(len(df_hard)),
        "kd_available_count": int(df_out["kd_available"].sum()) if "kd_available" in df_out.columns else 0,
        "structure_origin_counts": df_out["structure_origin"].value_counts().to_dict() if "structure_origin" in df_out.columns else {},
        "source_group_counts": df_out["source_group"].value_counts().to_dict() if "source_group" in df_out.columns else {},
        "evidence_tier_counts": df_out["evidence_tier"].value_counts().to_dict() if "evidence_tier" in df_out.columns else {},
        "hard_negative_type_counts": df_hard["neg_type"].value_counts().to_dict() if "neg_type" in df_hard.columns else {},
        "train_count": int(len(train_ids)),
        "val_count": int(len(val_ids)),
        "test_count": int(len(test_ids)),
        "feature_dim_expected": int(args.target_feature_dim),
        "feature_dim_actual_min": int(min(torch.load(p, map_location="cpu", weights_only=False)["x"].shape[1] for p in final_graph_dir.glob("*_interface.pt"))),
        "feature_dim_actual_max": int(max(torch.load(p, map_location="cpu", weights_only=False)["x"].shape[1] for p in final_graph_dir.glob("*_interface.pt"))),
    }
    (output_root / "processing_report.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")
    if errors:
        pd.DataFrame(errors).to_csv(output_root / "errors.csv", index=False, encoding="utf-8")

    if args.cleanup_base and base_cache_dir.exists():
        shutil.rmtree(base_cache_dir, ignore_errors=True)
        _log("CLEANUP", f"removed base cache: {base_cache_dir}")

    _log("DONE", f"output_root={output_root}")


if __name__ == "__main__":
    main()
