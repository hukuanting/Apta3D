#!/usr/bin/env python
from __future__ import annotations

import argparse
import collections
import hashlib
import json
import math
import random
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

import torch


def _is_zero(x: torch.Tensor, eps: float) -> torch.Tensor:
    return x.abs() <= eps


@dataclass
class RunningTensorStats:
    graphs_seen: int = 0
    graphs_all_zero: int = 0
    graphs_constant: int = 0
    total_elems: int = 0
    zero_elems: int = 0
    nan_elems: int = 0
    inf_elems: int = 0
    finite_sum: float = 0.0
    finite_sq_sum: float = 0.0
    finite_count: int = 0
    finite_min: float = math.inf
    finite_max: float = -math.inf
    row_all_zero_count: int = 0
    row_count: int = 0
    col_nonzero_graph_count: Optional[torch.Tensor] = None

    def update(self, x: torch.Tensor, zero_eps: float) -> None:
        self.graphs_seen += 1
        if not torch.is_tensor(x):
            return
        t = x.detach().cpu()
        if not t.is_floating_point():
            t = t.float()
        self.total_elems += int(t.numel())

        nan_mask = torch.isnan(t)
        inf_mask = torch.isinf(t)
        bad_mask = nan_mask | inf_mask
        self.nan_elems += int(nan_mask.sum().item())
        self.inf_elems += int(inf_mask.sum().item())

        if bad_mask.any():
            clean = t.clone()
            clean[bad_mask] = 1.0
        else:
            clean = t

        z = _is_zero(clean, zero_eps)
        self.zero_elems += int(z.sum().item())
        if clean.numel() > 0 and bool(z.all().item()):
            self.graphs_all_zero += 1
        if clean.numel() > 0 and float(clean.std(unbiased=False).item()) <= zero_eps:
            self.graphs_constant += 1

        finite = t[~bad_mask]
        if finite.numel() > 0:
            fsum = float(finite.sum().item())
            fsq = float((finite * finite).sum().item())
            self.finite_sum += fsum
            self.finite_sq_sum += fsq
            self.finite_count += int(finite.numel())
            self.finite_min = min(self.finite_min, float(finite.min().item()))
            self.finite_max = max(self.finite_max, float(finite.max().item()))

        if clean.ndim == 2:
            row_zero = _is_zero(clean, zero_eps).all(dim=1)
            self.row_all_zero_count += int(row_zero.sum().item())
            self.row_count += int(clean.size(0))
            col_nonzero = (~_is_zero(clean, zero_eps)).any(dim=0).to(torch.int64)
            if self.col_nonzero_graph_count is None:
                self.col_nonzero_graph_count = torch.zeros_like(col_nonzero)
            if int(self.col_nonzero_graph_count.numel()) == int(col_nonzero.numel()):
                self.col_nonzero_graph_count += col_nonzero

    def to_dict(self) -> dict:
        out = {
            "graphs_seen": int(self.graphs_seen),
            "graphs_all_zero": int(self.graphs_all_zero),
            "graphs_all_zero_ratio": float(self.graphs_all_zero / max(1, self.graphs_seen)),
            "graphs_constant": int(self.graphs_constant),
            "graphs_constant_ratio": float(self.graphs_constant / max(1, self.graphs_seen)),
            "total_elems": int(self.total_elems),
            "zero_elems": int(self.zero_elems),
            "zero_ratio": float(self.zero_elems / max(1, self.total_elems)),
            "nan_elems": int(self.nan_elems),
            "inf_elems": int(self.inf_elems),
            "finite_count": int(self.finite_count),
            "finite_mean": float(self.finite_sum / max(1, self.finite_count)),
            "finite_std": 0.0,
            "finite_min": None if self.finite_count == 0 else float(self.finite_min),
            "finite_max": None if self.finite_count == 0 else float(self.finite_max),
            "row_all_zero_count": int(self.row_all_zero_count),
            "row_all_zero_ratio": float(self.row_all_zero_count / max(1, self.row_count)),
        }
        if self.finite_count > 1:
            mean = self.finite_sum / self.finite_count
            var = max(0.0, self.finite_sq_sum / self.finite_count - mean * mean)
            out["finite_std"] = float(math.sqrt(var))
        if self.col_nonzero_graph_count is not None:
            g = max(1, self.graphs_seen)
            nz = self.col_nonzero_graph_count
            always_zero = (nz == 0).nonzero(as_tuple=False).view(-1).tolist()
            rarely_nonzero = (nz.float() / g < 0.01).nonzero(as_tuple=False).view(-1).tolist()
            ratio = (nz.float() / g).tolist()
            out["feature_dim"] = int(nz.numel())
            out["always_zero_feature_count"] = int(len(always_zero))
            out["always_zero_feature_idx_head20"] = always_zero[:20]
            out["rarely_nonzero_feature_count_lt1pct"] = int(len(rarely_nonzero))
            out["rarely_nonzero_feature_idx_head20"] = rarely_nonzero[:20]
            if int(nz.numel()) <= 128:
                out["nonzero_graph_ratio_by_feature"] = [float(v) for v in ratio]
        return out


def audit_pt_graphs(graph_dir: Path, max_graphs: int, seed: int, zero_eps: float, hash_key: str) -> dict:
    pt_files = sorted(graph_dir.glob("*.pt"))
    if max_graphs > 0 and len(pt_files) > max_graphs:
        rng = random.Random(seed)
        pt_files = sorted(rng.sample(pt_files, k=max_graphs))

    keys_to_track = [
        "x",
        "x_lock",
        "x_esm",
        "pos",
        "edge_attr",
        "dna_backbone_pos",
        "node_contact_mask",
        "node_min_contact_dist",
        "local_frames",
    ]
    stats: Dict[str, RunningTensorStats] = {k: RunningTensorStats() for k in keys_to_track}

    load_fail = []
    n_nodes = []
    n_edges = []
    contact_ratio = []
    min_contact_dist_zero_graphs = 0
    min_contact_dist_large_graphs = 0
    edge_attr_all_zero_graphs = 0
    hash_counter = collections.Counter()
    hash_total = 0

    for i, fp in enumerate(pt_files, start=1):
        try:
            g = torch.load(fp, map_location="cpu", weights_only=False)
            if not isinstance(g, dict):
                load_fail.append({"file": fp.name, "error": "not_dict"})
                continue
        except Exception as e:
            load_fail.append({"file": fp.name, "error": str(e)})
            continue

        x_lock = g.get("x_lock", g.get("x"))
        edge_index = g.get("edge_index")
        if torch.is_tensor(x_lock) and x_lock.ndim == 2:
            n_nodes.append(int(x_lock.size(0)))
        if torch.is_tensor(edge_index) and edge_index.ndim == 2 and edge_index.size(0) == 2:
            n_edges.append(int(edge_index.size(1)))

        for k in keys_to_track:
            v = g.get(k)
            if torch.is_tensor(v):
                stats[k].update(v, zero_eps=zero_eps)

        ncm = g.get("node_contact_mask")
        if torch.is_tensor(ncm) and ncm.numel() > 0:
            contact_ratio.append(float(ncm.float().mean().item()))

        nmd = g.get("node_min_contact_dist")
        if torch.is_tensor(nmd) and nmd.numel() > 0:
            t = nmd.float()
            if bool((t.abs() <= zero_eps).all().item()):
                min_contact_dist_zero_graphs += 1
            if bool((t > 100.0).any().item()):
                min_contact_dist_large_graphs += 1

        ea = g.get("edge_attr")
        if torch.is_tensor(ea) and ea.numel() > 0:
            if bool((ea.float().abs() <= zero_eps).all().item()):
                edge_attr_all_zero_graphs += 1

        if hash_key:
            h_t = g.get(hash_key)
            if torch.is_tensor(h_t):
                arr = h_t.detach().cpu().contiguous().numpy().tobytes()
                h = hashlib.sha1(arr).hexdigest()
                hash_counter[h] += 1
                hash_total += 1

        if i % 5000 == 0:
            print(f"[AUDIT] processed={i}/{len(pt_files)}", flush=True)

    def _summ(x: List[float]) -> dict:
        if not x:
            return {"count": 0, "mean": None, "std": None, "min": None, "max": None}
        t = torch.tensor(x, dtype=torch.float32)
        return {
            "count": int(t.numel()),
            "mean": float(t.mean().item()),
            "std": float(t.std(unbiased=False).item()),
            "min": float(t.min().item()),
            "max": float(t.max().item()),
        }

    out = {
        "graphs_requested": int(max_graphs) if max_graphs > 0 else -1,
        "graphs_found": int(len(sorted(graph_dir.glob('*.pt')))),
        "graphs_processed": int(len(pt_files)),
        "load_fail_count": int(len(load_fail)),
        "load_fail_head20": load_fail[:20],
        "shape_stats": {
            "num_nodes": _summ(n_nodes),
            "num_edges": _summ(n_edges),
            "node_contact_mask_mean": _summ(contact_ratio),
        },
        "suspicious_graph_counters": {
            "node_min_contact_dist_all_zero_graphs": int(min_contact_dist_zero_graphs),
            "node_min_contact_dist_with_values_gt100_graphs": int(min_contact_dist_large_graphs),
            "edge_attr_all_zero_graphs": int(edge_attr_all_zero_graphs),
        },
        "tensor_stats": {k: v.to_dict() for k, v in stats.items()},
    }
    if hash_key:
        dup_groups = [v for v in hash_counter.values() if v > 1]
        out["hash_duplicate_check"] = {
            "hash_key": str(hash_key),
            "hashed_graph_count": int(hash_total),
            "unique_hash_count": int(len(hash_counter)),
            "duplicate_hash_group_count": int(len(dup_groups)),
            "graphs_in_duplicate_groups": int(sum(dup_groups)),
            "max_duplicate_group_size": int(max(dup_groups)) if dup_groups else 1,
        }
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description="Audit .pt graph tensors for zero/mock-like patterns.")
    ap.add_argument("--graph_dir", required=True)
    ap.add_argument("--max_graphs", type=int, default=0, help="0 means all.")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--zero_eps", type=float, default=1e-8)
    ap.add_argument("--hash_key", default="x_lock", help="Tensor key to hash for duplicate-content detection; empty to disable.")
    ap.add_argument("--output_json", default="")
    args = ap.parse_args()

    graph_dir = Path(args.graph_dir)
    if not graph_dir.exists():
        raise FileNotFoundError(graph_dir)
    report = audit_pt_graphs(
        graph_dir,
        max_graphs=int(args.max_graphs),
        seed=int(args.seed),
        zero_eps=float(args.zero_eps),
        hash_key=str(args.hash_key).strip(),
    )
    text = json.dumps(report, indent=2)
    print(text)
    if args.output_json:
        Path(args.output_json).write_text(text, encoding="utf-8")


if __name__ == "__main__":
    main()
