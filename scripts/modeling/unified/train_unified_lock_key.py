#!/usr/bin/env python
from __future__ import annotations

import argparse
import json
import math
import random
from pathlib import Path
from typing import Dict, List
import sys

import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.nn.utils.rnn import pack_padded_sequence
from torch.optim import AdamW
from torch.optim.lr_scheduler import LambdaLR
from torch.utils.data import DataLoader, Dataset, Subset
from torch_geometric.data import Batch, Data
from tqdm import tqdm

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.modeling.config import NUCLEIC_ACID_VOCAB, PretrainConfig
from scripts.modeling.core_models import AptaGen3D

DNA_COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
G4_PATTERN = r"(?=(G{3,}[ATCG]{1,7}G{3,}[ATCG]{1,7}G{3,}[ATCG]{1,7}G{3,}))"


def set_seed(seed: int) -> None:
    random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)


def _safe_graph(graph_dir: Path, sample_id: str) -> dict:
    g = torch.load(graph_dir / f"{sample_id}.pt", map_location="cpu", weights_only=False)
    x_lock = g.get("x_lock", g["x"]).float()
    x_esm = g.get("x_esm", torch.zeros((x_lock.size(0), 0), dtype=torch.float32)).float()
    if x_esm.ndim == 1:
        x_esm = x_esm.unsqueeze(-1)
    pos = g.get("pos", torch.zeros((x_lock.size(0), 3), dtype=torch.float32)).float()
    edge_index = g.get("edge_index")
    if edge_index is None:
        if x_lock.size(0) > 1:
            src = torch.arange(0, x_lock.size(0) - 1, dtype=torch.long)
            dst = src + 1
            edge_index = torch.stack([torch.cat([src, dst]), torch.cat([dst, src])], dim=0)
        else:
            edge_index = torch.zeros((2, 0), dtype=torch.long)
    edge_attr = g.get("edge_attr")
    if edge_attr is None:
        edge_attr = torch.zeros((edge_index.size(1), 32), dtype=torch.float32)
    else:
        edge_attr = edge_attr.float()
    return {
        "x_lock": x_lock,
        "x_esm": x_esm,
        "pos": pos,
        "edge_index": edge_index.long(),
        "edge_attr": edge_attr,
    }


def _build_batch(graphs: List[dict]) -> dict:
    pyg = []
    x_lock = []
    x_esm = []
    for g in graphs:
        x_lock.append(g["x_lock"])
        x_esm.append(g["x_esm"])
        pyg.append(Data(x=g["x_lock"], pos=g["pos"], edge_index=g["edge_index"], edge_attr=g["edge_attr"]))
    b = Batch.from_data_list(pyg)
    return {
        "x_lock": torch.cat(x_lock, dim=0),
        "x_esm": torch.cat(x_esm, dim=0) if x_esm else torch.zeros((0, 0), dtype=torch.float32),
        "pos": b.pos,
        "edge_index": b.edge_index,
        "edge_attr": b.edge_attr,
        "batch": b.batch,
    }


def _seq_to_tokens(seq: str, max_seq_len: int) -> List[int]:
    s = "".join(ch for ch in str(seq or "").upper() if ch in {"A", "C", "G", "T"})
    core = [NUCLEIC_ACID_VOCAB.get(ch, NUCLEIC_ACID_VOCAB["N"]) for ch in s]
    toks = [NUCLEIC_ACID_VOCAB["<sos>"]] + core + [NUCLEIC_ACID_VOCAB["<eos>"]]
    if max_seq_len > 0:
        toks = toks[:max_seq_len]
    return toks


def _pad_tokens(token_lists: List[List[int]]) -> tuple[torch.Tensor, torch.Tensor]:
    lengths = [len(t) for t in token_lists]
    max_len = max(2, max(lengths) if lengths else 2)
    out = torch.full((len(token_lists), max_len), NUCLEIC_ACID_VOCAB["<pad>"], dtype=torch.long)
    for i, toks in enumerate(token_lists):
        if toks:
            out[i, : len(toks)] = torch.tensor(toks, dtype=torch.long)
    return out, torch.tensor(lengths, dtype=torch.long)


def _max_run(s: str, allowed: set[str]) -> int:
    best = 0
    cur = 0
    for ch in s:
        if ch in allowed:
            cur += 1
            best = max(best, cur)
        else:
            cur = 0
    return best


def _fold_features(seq: str) -> List[float]:
    import re

    s = "".join(ch for ch in str(seq or "").upper() if ch in {"A", "C", "G", "T"})
    n = len(s)
    if n == 0:
        return [0.0] * 8
    gc = (s.count("G") + s.count("C")) / n
    rc = "".join(DNA_COMP.get(ch, "N") for ch in reversed(s))
    self_match = sum(1 for a, b in zip(s, rc) if a == b) / n
    g4_like = 1.0 if len(re.findall(G4_PATTERN, s)) > 0 else 0.0
    return [
        min(1.0, n / 150.0),
        gc,
        min(1.0, _max_run(s, {"G"}) / 10.0),
        min(1.0, _max_run(s, {"G", "C"}) / 14.0),
        min(1.0, _max_run(s, {"A", "T"}) / 14.0),
        self_match,
        g4_like,
        float(len(set(s)) / 4.0),
    ]


class UnifiedCompetitionDataset(Dataset):
    def __init__(
        self,
        dataset_root: str,
        pair_file: str,
        num_negatives: int = 3,
        max_anchors: int = 0,
        seed: int = 42,
    ):
        self.root = Path(dataset_root)
        self.graph_dir = self.root / "graphs"
        self.meta_path = self.root / "metadata.parquet"
        self.num_negatives = max(1, int(num_negatives))
        self.rng = random.Random(seed)

        if not self.meta_path.exists():
            raise FileNotFoundError(self.meta_path)
        df_meta = pd.read_parquet(self.meta_path)
        df_pairs = pd.read_parquet(pair_file).copy()
        if "negative_binding_score" not in df_pairs.columns:
            df_pairs["negative_binding_score"] = 0.5
        if "hard_negative_type" not in df_pairs.columns:
            df_pairs["hard_negative_type"] = "unknown"

        graph_ids = {p.stem for p in self.graph_dir.glob("*.pt")}
        df_pairs["anchor_sample_id"] = df_pairs["anchor_sample_id"].astype(str)
        df_pairs["negative_sample_id"] = df_pairs["negative_sample_id"].astype(str)
        keep = df_pairs["anchor_sample_id"].isin(graph_ids) & df_pairs["negative_sample_id"].isin(graph_ids)
        df_pairs = df_pairs[keep].copy().reset_index(drop=True)
        if df_pairs.empty:
            raise RuntimeError("No valid competition pairs with graph artifacts.")

        meta_seq = {}
        if {"sample_id", "dna_sequence"}.issubset(df_meta.columns):
            for _, r in df_meta.iterrows():
                meta_seq[str(r["sample_id"])] = str(r.get("dna_sequence", ""))

        anchors = []
        for aid, g in df_pairs.groupby("anchor_sample_id"):
            negs = []
            for _, r in g.iterrows():
                negs.append(
                    {
                        "id": str(r["negative_sample_id"]),
                        "score": float(r.get("negative_binding_score", 0.5)),
                        "type": str(r.get("hard_negative_type", "unknown")),
                    }
                )
            key_seq = str(g.iloc[0].get("pair_key_sequence", "") or "").strip().upper()
            if not key_seq:
                key_seq = str(meta_seq.get(str(aid), "")).strip().upper()
            if not key_seq:
                continue
            anchors.append(
                {
                    "anchor_id": str(aid),
                    "key_seq": key_seq,
                    "negatives": negs,
                    "pdb_id": str(g.iloc[0].get("pdb_id", "UNKNOWN")),
                }
            )
        if not anchors:
            raise RuntimeError("No anchors after filtering for key sequence.")
        if max_anchors > 0 and len(anchors) > max_anchors:
            anchors = self.rng.sample(anchors, k=max_anchors)
        self.anchors = anchors

    def __len__(self) -> int:
        return len(self.anchors)

    def _sample_negs(self, negs: List[dict]) -> List[dict]:
        if len(negs) >= self.num_negatives:
            sorted_negs = sorted(negs, key=lambda x: float(x.get("score", 0.0)), reverse=True)
            picked = [sorted_negs[0]]
            pool = sorted_negs[1:] if len(sorted_negs) > 1 else sorted_negs
            while len(picked) < self.num_negatives:
                w = [max(1e-3, float(x.get("score", 0.0)) + 0.05) for x in pool]
                picked.append(self.rng.choices(pool, weights=w, k=1)[0])
            return picked
        w = [max(1e-3, float(x.get("score", 0.0)) + 0.05) for x in negs]
        return self.rng.choices(negs, weights=w, k=self.num_negatives)

    def __getitem__(self, idx: int) -> dict:
        row = self.anchors[idx]
        negs = self._sample_negs(row["negatives"])
        key_seq = row["key_seq"]
        return {
            "anchor_id": row["anchor_id"],
            "pdb_id": row["pdb_id"],
            "anchor_graph": _safe_graph(self.graph_dir, row["anchor_id"]),
            "key_seq": key_seq,
            "key_fold": _fold_features(key_seq),
            "negatives": [
                {
                    "id": n["id"],
                    "graph": _safe_graph(self.graph_dir, n["id"]),
                    "score": float(n.get("score", 0.5)),
                    "type": str(n.get("type", "unknown")),
                }
                for n in negs
            ],
        }


class UnifiedCollator:
    def __init__(self, max_seq_len: int):
        self.max_seq_len = int(max_seq_len)

    def __call__(self, items: List[dict]) -> dict:
        anchors = [x["anchor_graph"] for x in items]
        neg_graphs = []
        neg_scores = []
        neg_types = []
        n_per_anchor = []
        for x in items:
            n_per_anchor.append(len(x["negatives"]))
            neg_graphs.extend([n["graph"] for n in x["negatives"]])
            neg_scores.append([float(n["score"]) for n in x["negatives"]])
            neg_types.append([str(n["type"]) for n in x["negatives"]])
        nneg = n_per_anchor[0] if n_per_anchor else 1
        key_toks, key_len = _pad_tokens([_seq_to_tokens(x["key_seq"], max_seq_len=self.max_seq_len) for x in items])
        fold_dim = len(items[0]["key_fold"]) if items else 0
        key_fold = (
            torch.tensor([x["key_fold"] for x in items], dtype=torch.float32)
            if fold_dim > 0
            else torch.zeros((len(items), 0), dtype=torch.float32)
        )
        return {
            "anchor": _build_batch(anchors),
            "negative": _build_batch(neg_graphs),
            "neg_scores": torch.tensor(neg_scores, dtype=torch.float32),
            "neg_types": neg_types,
            "num_negatives": int(nneg),
            "key_tokens": key_toks,
            "key_lengths": key_len,
            "key_padding_mask": key_toks.eq(NUCLEIC_ACID_VOCAB["<pad>"]),
            "key_fold": key_fold,
            "anchor_ids": [x["anchor_id"] for x in items],
            "pdb_ids": [x["pdb_id"] for x in items],
        }


class ESMProjectionGate(nn.Module):
    def __init__(self, esm_in_dim: int, esm_proj_dim: int, gate_init: float, gate_max: float):
        super().__init__()
        self.esm_proj_dim = int(max(0, esm_proj_dim))
        self.gate_max = float(max(1e-6, gate_max))
        init_ratio = min(max(gate_init / self.gate_max, 1e-6), 1 - 1e-6)
        self.alpha_logit = nn.Parameter(torch.tensor(math.log(init_ratio / (1.0 - init_ratio)), dtype=torch.float32))
        self.esm_proj = None
        if esm_in_dim > 0 and self.esm_proj_dim > 0:
            self.esm_proj = nn.Linear(esm_in_dim, self.esm_proj_dim)

    def gate_value(self):
        return torch.sigmoid(self.alpha_logit) * self.gate_max

    def forward(self, x_lock: torch.Tensor, x_esm: torch.Tensor):
        if self.esm_proj is None:
            if self.esm_proj_dim > 0:
                z = torch.zeros((x_lock.size(0), self.esm_proj_dim), dtype=x_lock.dtype, device=x_lock.device)
                return torch.cat([x_lock, z], dim=-1)
            return x_lock
        return torch.cat([x_lock, self.gate_value() * self.esm_proj(x_esm)], dim=-1)


class DNASeqEncoder(nn.Module):
    def __init__(
        self,
        emb_dim: int = 32,
        hidden_dim: int = 64,
        num_tokens: int = 10,
        aux_dim: int = 0,
        aux_proj_dim: int = 16,
    ):
        super().__init__()
        self.embedding = nn.Embedding(num_tokens, emb_dim, padding_idx=NUCLEIC_ACID_VOCAB["<pad>"])
        self.encoder = nn.GRU(emb_dim, hidden_dim, batch_first=True, bidirectional=True)
        self.aux_proj = None
        out_dim = int(hidden_dim * 2)
        if int(aux_dim) > 0 and int(aux_proj_dim) > 0:
            self.aux_proj = nn.Sequential(nn.Linear(aux_dim, aux_proj_dim), nn.GELU())
            out_dim += int(aux_proj_dim)
        self.out_dim = out_dim

    def forward(self, tokens: torch.Tensor, lengths: torch.Tensor, aux_feat: torch.Tensor | None = None) -> torch.Tensor:
        lengths = lengths.clamp(min=1)
        emb = self.embedding(tokens)
        packed = pack_padded_sequence(emb, lengths.cpu(), batch_first=True, enforce_sorted=False)
        _, h = self.encoder(packed)
        out = torch.cat([h[-2], h[-1]], dim=-1)
        if self.aux_proj is not None and aux_feat is not None:
            out = torch.cat([out, self.aux_proj(aux_feat)], dim=-1)
        return out


class LockKeyScorer(nn.Module):
    def __init__(self, site_dim: int, key_dim: int, dropout: float = 0.15):
        super().__init__()
        self.key_proj = nn.Linear(key_dim, site_dim)
        in_dim = site_dim * 4
        self.net = nn.Sequential(
            nn.Linear(in_dim, site_dim),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(site_dim, site_dim // 2),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(site_dim // 2, 1),
        )

    def forward(self, site_repr: torch.Tensor, key_repr: torch.Tensor) -> torch.Tensor:
        k = self.key_proj(key_repr)
        z = torch.cat([site_repr, k, site_repr * k, torch.abs(site_repr - k)], dim=-1)
        return self.net(z).squeeze(-1)


def _encode_site(
    model: AptaGen3D,
    gate: ESMProjectionGate,
    graph_batch: dict,
    device: torch.device,
    lock_scale: float,
    esm_scale: float,
    return_dense: bool = False,
):
    x_lock = graph_batch["x_lock"].to(device, non_blocking=True) * lock_scale
    x_esm = graph_batch["x_esm"].to(device, non_blocking=True) * esm_scale
    x = gate(x_lock, x_esm)
    edge_index = graph_batch["edge_index"].to(device, non_blocking=True)
    edge_attr = graph_batch["edge_attr"].to(device, non_blocking=True)
    graph_idx = graph_batch["batch"].to(device, non_blocking=True)
    prot_repr, prot_mask = model.protein_encoder(x, edge_index, graph_idx, edge_attr=edge_attr)
    pooled = (prot_repr * prot_mask.unsqueeze(-1).float()).sum(dim=1) / prot_mask.sum(dim=1, keepdim=True).clamp(min=1)
    if return_dense:
        return pooled, prot_repr, prot_mask
    return pooled


def _group_split_indices(dataset: UnifiedCompetitionDataset, val_split: float, seed: int):
    groups: Dict[str, List[int]] = {}
    for i, row in enumerate(dataset.anchors):
        groups.setdefault(str(row["pdb_id"]), []).append(i)
    pdb_ids = sorted(groups.keys())
    rng = random.Random(seed)
    rng.shuffle(pdb_ids)
    n_val = max(1, int(round(len(pdb_ids) * val_split)))
    val_set = set(pdb_ids[:n_val])
    train_idx = []
    val_idx = []
    for pdb_id, idxs in groups.items():
        (val_idx if pdb_id in val_set else train_idx).extend(idxs)
    if not train_idx or not val_idx:
        all_idx = list(range(len(dataset)))
        rng.shuffle(all_idx)
        cut = max(1, int(0.9 * len(all_idx)))
        train_idx = all_idx[:cut]
        val_idx = all_idx[cut:]
    return sorted(train_idx), sorted(val_idx)


def _safe_mean(v_sum: float, n: int) -> float:
    return float(v_sum) / float(max(1, n))


def run(args):
    set_seed(args.seed)
    device = torch.device("cpu" if args.force_cpu else ("cuda" if torch.cuda.is_available() else "cpu"))
    if device.type == "cuda":
        torch.backends.cudnn.benchmark = True
        torch.backends.cuda.matmul.allow_tf32 = True
    print(f"[INIT] device={device} num_workers={args.num_workers}")

    ds = UnifiedCompetitionDataset(
        dataset_root=args.dataset_root,
        pair_file=args.pair_file,
        num_negatives=args.num_negatives,
        max_anchors=args.max_anchors,
        seed=args.seed,
    )
    train_idx, val_idx = _group_split_indices(ds, val_split=args.val_split, seed=args.seed)
    ds_train = Subset(ds, train_idx)
    ds_val = Subset(ds, val_idx)
    print(f"[DATA] anchors_total={len(ds)} train={len(ds_train)} val={len(ds_val)} num_neg={args.num_negatives}")

    collate = UnifiedCollator(max_seq_len=args.max_seq_len)
    loader_workers = max(0, int(args.num_workers))
    loader_kwargs = {
        "num_workers": loader_workers,
        "pin_memory": bool(device.type == "cuda"),
        "persistent_workers": bool(loader_workers > 0),
        "collate_fn": collate,
    }
    if loader_workers > 0:
        loader_kwargs["prefetch_factor"] = max(2, int(args.prefetch_factor))
    train_loader = DataLoader(ds_train, batch_size=args.batch_size, shuffle=True, **loader_kwargs)
    val_loader = DataLoader(ds_val, batch_size=args.batch_size, shuffle=False, **loader_kwargs)
    # Windows multiprocessing can fail in some environments (spawn/pipe permissions).
    # Fall back to single-process loading to keep long jobs running.
    if loader_workers > 0:
        try:
            _it = iter(train_loader)
            next(_it)
        except Exception as e:
            print(f"[WARN] DataLoader multiprocessing failed ({type(e).__name__}: {e}); fallback to num_workers=0")
            loader_kwargs_fallback = dict(loader_kwargs)
            loader_kwargs_fallback["num_workers"] = 0
            loader_kwargs_fallback["persistent_workers"] = False
            loader_kwargs_fallback.pop("prefetch_factor", None)
            train_loader = DataLoader(ds_train, batch_size=args.batch_size, shuffle=True, **loader_kwargs_fallback)
            val_loader = DataLoader(ds_val, batch_size=args.batch_size, shuffle=False, **loader_kwargs_fallback)

    sample = ds[0]
    lock_dim = int(sample["anchor_graph"]["x_lock"].size(1))
    esm_in_dim = int(sample["anchor_graph"]["x_esm"].size(1))
    esm_proj_dim = int(max(0, args.esm_proj_dim if esm_in_dim > 0 else 0))
    fold_dim = len(sample["key_fold"])
    fused_dim = lock_dim + (esm_proj_dim if esm_proj_dim > 0 else 0)

    cfg = PretrainConfig()
    cfg.atom_feature_dim = fused_dim
    cfg.edge_dim = int(sample["anchor_graph"]["edge_attr"].size(1)) if sample["anchor_graph"]["edge_attr"].ndim == 2 else cfg.edge_dim
    cfg.max_seq_len = args.max_seq_len

    model = AptaGen3D(cfg).to(device)
    gate = ESMProjectionGate(esm_in_dim=esm_in_dim, esm_proj_dim=esm_proj_dim, gate_init=args.esm_gate_init, gate_max=args.esm_gate_max).to(device)
    key_encoder = DNASeqEncoder(
        emb_dim=args.dna_emb_dim,
        hidden_dim=args.dna_hidden_dim,
        num_tokens=len(NUCLEIC_ACID_VOCAB),
        aux_dim=(0 if args.disable_folding_features else fold_dim),
        aux_proj_dim=args.dna_fold_proj_dim,
    ).to(device)
    scorer = LockKeyScorer(site_dim=cfg.hidden_dim, key_dim=key_encoder.out_dim, dropout=args.head_dropout).to(device)

    if args.init_ckpt:
        ckpt = torch.load(args.init_ckpt, map_location=device, weights_only=False)
        state = ckpt["model_state_dict"] if isinstance(ckpt, dict) and "model_state_dict" in ckpt else ckpt
        missing, unexpected = model.load_state_dict(state, strict=False)
        print(f"[INIT_CKPT] loaded={args.init_ckpt} missing={len(missing)} unexpected={len(unexpected)}")

    params = list(model.parameters()) + list(gate.parameters()) + list(key_encoder.parameters()) + list(scorer.parameters())
    optim = AdamW(params, lr=args.lr, weight_decay=args.weight_decay)
    total_steps = max(1, math.ceil(len(train_loader) / max(1, args.grad_accum_steps)) * args.epochs)
    warmup_steps = int(args.warmup_steps) if args.warmup_steps > 0 else max(1, int(total_steps * args.warmup_ratio))

    def _lr(step: int):
        if step < warmup_steps:
            return float(step + 1) / float(max(1, warmup_steps))
        p = (step - warmup_steps) / max(1, total_steps - warmup_steps)
        c = 0.5 * (1.0 + math.cos(math.pi * p))
        return args.min_lr_ratio + (1.0 - args.min_lr_ratio) * c

    scheduler = LambdaLR(optim, lr_lambda=_lr)
    try:
        scaler = torch.amp.GradScaler("cuda", enabled=(args.use_amp and device.type == "cuda"))
    except TypeError:
        scaler = torch.cuda.amp.GradScaler(enabled=(args.use_amp and device.type == "cuda"))

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "config_unified.json").write_text(json.dumps(vars(args), indent=2), encoding="utf-8")

    bce = nn.BCEWithLogitsLoss()
    ce_ignore = NUCLEIC_ACID_VOCAB["<pad>"]
    best_metric = -1e9
    bad_epochs = 0
    start_epoch = 1

    if args.resume:
        latest = out_dir / "latest.pt"
        if latest.exists():
            ckpt = torch.load(latest, map_location=device, weights_only=False)
            model.load_state_dict(ckpt["model_state_dict"], strict=True)
            gate.load_state_dict(ckpt["gate_state_dict"], strict=True)
            key_encoder.load_state_dict(ckpt["key_encoder_state_dict"], strict=True)
            scorer.load_state_dict(ckpt["scorer_state_dict"], strict=True)
            optim.load_state_dict(ckpt["optimizer_state_dict"])
            scheduler.load_state_dict(ckpt["scheduler_state_dict"])
            if "scaler_state_dict" in ckpt and ckpt["scaler_state_dict"] is not None:
                scaler.load_state_dict(ckpt["scaler_state_dict"])
            best_metric = float(ckpt.get("best_metric", best_metric))
            start_epoch = int(ckpt.get("epoch", 0)) + 1
            bad_epochs = int(ckpt.get("bad_epochs", 0))
            print(f"[RESUME] epoch={start_epoch} best_metric={best_metric:.4f}")

    for epoch in range(start_epoch, args.epochs + 1):
        model.train()
        gate.train()
        key_encoder.train()
        scorer.train()
        optim.zero_grad(set_to_none=True)
        tr = {"loss": 0.0, "seq": 0.0, "spec": 0.0, "rank_acc": 0.0}
        tr_type_num = {
            "same_pdb_other_site_strict": 0.0,
            "same_pdb_risk_relaxed": 0.0,
            "same_pdb_best_effort_decoy": 0.0,
        }
        tr_type_den = {
            "same_pdb_other_site_strict": 0,
            "same_pdb_risk_relaxed": 0,
            "same_pdb_best_effort_decoy": 0,
        }

        it = tqdm(train_loader, desc=f"[Train E{epoch}]", dynamic_ncols=True, disable=bool(args.disable_tqdm))
        for bi, batch in enumerate(it, start=1):
            nneg = int(batch["num_negatives"])
            with torch.amp.autocast(device_type=device.type, enabled=(args.use_amp and device.type == "cuda")):
                a_pool, a_repr, a_mask = _encode_site(model, gate, batch["anchor"], device, args.lock_feature_scale, args.esm_feature_scale, True)
                n_pool = _encode_site(model, gate, batch["negative"], device, args.lock_feature_scale, args.esm_feature_scale, False)
                bsz = a_pool.size(0)
                n_pool = n_pool.view(bsz, nneg, -1)

                key_toks = batch["key_tokens"].to(device, non_blocking=True)
                key_len = batch["key_lengths"].to(device, non_blocking=True)
                key_fold = batch["key_fold"].to(device, non_blocking=True)
                key_aux = None if args.disable_folding_features else key_fold
                key_vec = key_encoder(key_toks, key_len, key_aux)

                pos_logit = scorer(a_pool, key_vec)
                key_rep = key_vec.unsqueeze(1).expand(-1, nneg, -1).reshape(bsz * nneg, -1)
                neg_logit = scorer(n_pool.reshape(bsz * nneg, -1), key_rep).view(bsz, nneg)

                pos_t = torch.ones_like(pos_logit) * (1.0 - args.label_smoothing_cls)
                neg_score_all = batch["neg_scores"].to(device, non_blocking=True)
                neg_t = torch.clamp(
                    torch.zeros_like(neg_logit) + args.label_smoothing_cls + args.neg_target_alpha * neg_score_all,
                    min=args.label_smoothing_cls,
                    max=args.neg_target_max,
                )
                pos_loss = bce(pos_logit, pos_t)
                neg_loss = bce(neg_logit, neg_t)

                hardest_neg = neg_logit.max(dim=1).values
                neg_score = neg_score_all.max(dim=1).values
                rank_w = 1.0 + args.hardness_weight * neg_score
                margin_eff = args.margin * (1.0 - args.margin_adapt_by_hardness * torch.clamp(neg_score, 0.0, 1.0))
                margin_eff = torch.clamp(margin_eff, min=args.margin_floor_ratio * args.margin)
                rank_term = margin_eff - (pos_logit - hardest_neg)
                if args.rank_loss == "softplus":
                    rank_loss = (F.softplus(rank_term) * rank_w).mean()
                else:
                    rank_loss = (F.relu(rank_term) * rank_w).mean()
                spec_loss = pos_loss + neg_loss + args.lambda_rank * rank_loss

                inp = key_toks[:, :-1]
                tgt = key_toks[:, 1:]
                pad_mask = batch["key_padding_mask"][:, :-1].to(device, non_blocking=True)
                logits, _ = model.decoder(inp, a_repr, tgt_padding_mask=pad_mask, protein_padding_mask=a_mask)
                seq_loss = F.cross_entropy(
                    logits.reshape(-1, logits.size(-1)),
                    tgt.reshape(-1),
                    ignore_index=ce_ignore,
                    label_smoothing=float(max(0.0, args.label_smoothing_seq)),
                )

                loss = args.lambda_spec * spec_loss + args.lambda_seq * seq_loss
                loss_step = loss / max(1, args.grad_accum_steps)

            scaler.scale(loss_step).backward()
            do_step = (bi % max(1, args.grad_accum_steps) == 0) or (bi == len(train_loader))
            if do_step:
                scaler.unscale_(optim)
                torch.nn.utils.clip_grad_norm_(params, args.max_grad_norm)
                scaler.step(optim)
                scaler.update()
                optim.zero_grad(set_to_none=True)
                scheduler.step()

            with torch.no_grad():
                rank_hit = (pos_logit > hardest_neg).float()
                rank_acc = rank_hit.mean().item()
                hardest_idx = neg_logit.argmax(dim=1).detach().cpu().tolist()
                neg_types = batch.get("neg_types", [])
                for bi2, hi in enumerate(hardest_idx):
                    if bi2 >= len(neg_types):
                        continue
                    tname = str(neg_types[bi2][hi]) if hi < len(neg_types[bi2]) else "unknown"
                    if tname in tr_type_num:
                        tr_type_num[tname] += float(rank_hit[bi2].item())
                        tr_type_den[tname] += 1
            tr["loss"] += float(loss.item())
            tr["seq"] += float(seq_loss.item())
            tr["spec"] += float(spec_loss.item())
            tr["rank_acc"] += float(rank_acc)
            if bi % max(1, args.log_interval) == 0 or bi == len(train_loader):
                it.set_postfix(
                    loss=f"{(tr['loss']/bi):.4f}",
                    seq=f"{(tr['seq']/bi):.4f}",
                    spec=f"{(tr['spec']/bi):.4f}",
                    rank_acc=f"{(tr['rank_acc']/bi):.4f}",
                    lr=f"{optim.param_groups[0]['lr']:.2e}",
                )

        for k in tr:
            tr[k] /= max(1, len(train_loader))
        tr_strict_acc = _safe_mean(tr_type_num["same_pdb_other_site_strict"], tr_type_den["same_pdb_other_site_strict"])
        tr_relaxed_acc = _safe_mean(tr_type_num["same_pdb_risk_relaxed"], tr_type_den["same_pdb_risk_relaxed"])
        tr_decoy_acc = _safe_mean(tr_type_num["same_pdb_best_effort_decoy"], tr_type_den["same_pdb_best_effort_decoy"])

        model.eval()
        gate.eval()
        key_encoder.eval()
        scorer.eval()
        va = {"loss": 0.0, "seq": 0.0, "spec": 0.0, "rank_acc": 0.0}
        va_type_num = {
            "same_pdb_other_site_strict": 0.0,
            "same_pdb_risk_relaxed": 0.0,
            "same_pdb_best_effort_decoy": 0.0,
        }
        va_type_den = {
            "same_pdb_other_site_strict": 0,
            "same_pdb_risk_relaxed": 0,
            "same_pdb_best_effort_decoy": 0,
        }
        with torch.no_grad():
            for batch in tqdm(val_loader, desc=f"[Val E{epoch}]", dynamic_ncols=True, disable=bool(args.disable_tqdm)):
                nneg = int(batch["num_negatives"])
                a_pool, a_repr, a_mask = _encode_site(model, gate, batch["anchor"], device, args.lock_feature_scale, args.esm_feature_scale, True)
                n_pool = _encode_site(model, gate, batch["negative"], device, args.lock_feature_scale, args.esm_feature_scale, False)
                bsz = a_pool.size(0)
                n_pool = n_pool.view(bsz, nneg, -1)

                key_toks = batch["key_tokens"].to(device, non_blocking=True)
                key_len = batch["key_lengths"].to(device, non_blocking=True)
                key_fold = batch["key_fold"].to(device, non_blocking=True)
                key_aux = None if args.disable_folding_features else key_fold
                key_vec = key_encoder(key_toks, key_len, key_aux)

                pos_logit = scorer(a_pool, key_vec)
                key_rep = key_vec.unsqueeze(1).expand(-1, nneg, -1).reshape(bsz * nneg, -1)
                neg_logit = scorer(n_pool.reshape(bsz * nneg, -1), key_rep).view(bsz, nneg)

                pos_t = torch.ones_like(pos_logit) * (1.0 - args.label_smoothing_cls)
                neg_score_all = batch["neg_scores"].to(device, non_blocking=True)
                neg_t = torch.clamp(
                    torch.zeros_like(neg_logit) + args.label_smoothing_cls + args.neg_target_alpha * neg_score_all,
                    min=args.label_smoothing_cls,
                    max=args.neg_target_max,
                )
                pos_loss = bce(pos_logit, pos_t)
                neg_loss = bce(neg_logit, neg_t)
                hardest_neg = neg_logit.max(dim=1).values
                neg_score = neg_score_all.max(dim=1).values
                rank_w = 1.0 + args.hardness_weight * neg_score
                margin_eff = args.margin * (1.0 - args.margin_adapt_by_hardness * torch.clamp(neg_score, 0.0, 1.0))
                margin_eff = torch.clamp(margin_eff, min=args.margin_floor_ratio * args.margin)
                rank_term = margin_eff - (pos_logit - hardest_neg)
                if args.rank_loss == "softplus":
                    rank_loss = (F.softplus(rank_term) * rank_w).mean()
                else:
                    rank_loss = (F.relu(rank_term) * rank_w).mean()
                spec_loss = pos_loss + neg_loss + args.lambda_rank * rank_loss

                inp = key_toks[:, :-1]
                tgt = key_toks[:, 1:]
                pad_mask = batch["key_padding_mask"][:, :-1].to(device, non_blocking=True)
                logits, _ = model.decoder(inp, a_repr, tgt_padding_mask=pad_mask, protein_padding_mask=a_mask)
                seq_loss = F.cross_entropy(
                    logits.reshape(-1, logits.size(-1)),
                    tgt.reshape(-1),
                    ignore_index=ce_ignore,
                    label_smoothing=float(max(0.0, args.label_smoothing_seq)),
                )
                loss = args.lambda_spec * spec_loss + args.lambda_seq * seq_loss

                va["loss"] += float(loss.item())
                va["seq"] += float(seq_loss.item())
                va["spec"] += float(spec_loss.item())
                rank_hit = (pos_logit > hardest_neg).float()
                va["rank_acc"] += float(rank_hit.mean().item())
                hardest_idx = neg_logit.argmax(dim=1).detach().cpu().tolist()
                neg_types = batch.get("neg_types", [])
                for bi2, hi in enumerate(hardest_idx):
                    if bi2 >= len(neg_types):
                        continue
                    tname = str(neg_types[bi2][hi]) if hi < len(neg_types[bi2]) else "unknown"
                    if tname in va_type_num:
                        va_type_num[tname] += float(rank_hit[bi2].item())
                        va_type_den[tname] += 1

        for k in va:
            va[k] /= max(1, len(val_loader))
        va_strict_acc = _safe_mean(va_type_num["same_pdb_other_site_strict"], va_type_den["same_pdb_other_site_strict"])
        va_relaxed_acc = _safe_mean(va_type_num["same_pdb_risk_relaxed"], va_type_den["same_pdb_risk_relaxed"])
        va_decoy_acc = _safe_mean(va_type_num["same_pdb_best_effort_decoy"], va_type_den["same_pdb_best_effort_decoy"])
        metric = va["rank_acc"] - args.metric_seq_penalty * va["seq"]
        print(
            f"[epoch {epoch}] train_loss={tr['loss']:.4f} train_rank_acc={tr['rank_acc']:.4f} "
            f"val_loss={va['loss']:.4f} val_rank_acc={va['rank_acc']:.4f} val_seq={va['seq']:.4f} "
            f"metric={metric:.4f} gate={float(gate.gate_value().detach().cpu()):.4f} lr={optim.param_groups[0]['lr']:.2e} "
            f"acc[str/rx/dc]={va_strict_acc:.3f}/{va_relaxed_acc:.3f}/{va_decoy_acc:.3f}"
        )

        improved = metric > (best_metric + args.metric_min_delta)
        if improved:
            best_metric = metric
            bad_epochs = 0
        else:
            bad_epochs += 1

        state = {
            "epoch": epoch,
            "model_state_dict": model.state_dict(),
            "gate_state_dict": gate.state_dict(),
            "key_encoder_state_dict": key_encoder.state_dict(),
            "scorer_state_dict": scorer.state_dict(),
            "optimizer_state_dict": optim.state_dict(),
            "scheduler_state_dict": scheduler.state_dict(),
            "scaler_state_dict": scaler.state_dict() if (args.use_amp and device.type == "cuda") else None,
            "val_rank_acc": va["rank_acc"],
            "val_strict_acc": va_strict_acc,
            "val_relaxed_acc": va_relaxed_acc,
            "val_decoy_acc": va_decoy_acc,
            "train_strict_acc": tr_strict_acc,
            "train_relaxed_acc": tr_relaxed_acc,
            "train_decoy_acc": tr_decoy_acc,
            "val_seq_loss": va["seq"],
            "val_total_loss": va["loss"],
            "metric": metric,
            "best_metric": best_metric,
            "bad_epochs": bad_epochs,
            "cfg_atom_feature_dim": cfg.atom_feature_dim,
            "cfg_edge_dim": cfg.edge_dim,
        }
        torch.save(state, out_dir / "latest.pt")
        if improved:
            torch.save(state, out_dir / "best.pt")
            print(f"[BEST] epoch={epoch} metric={metric:.4f} val_rank_acc={va['rank_acc']:.4f} val_seq={va['seq']:.4f}")

        if epoch >= args.early_stop_start and bad_epochs >= args.early_stop_patience:
            print(f"[EARLY_STOP] epoch={epoch} bad_epochs={bad_epochs}")
            break
        if device.type == "cuda" and args.clear_cuda_cache_every > 0 and (epoch % args.clear_cuda_cache_every == 0):
            torch.cuda.empty_cache()

    print(f"[DONE] best_metric={best_metric:.4f}")


def main():
    ap = argparse.ArgumentParser(description="Unified single-stage lock-key training (target-vs-off-target competition).")
    ap.add_argument("--dataset_root", required=True)
    ap.add_argument("--pair_file", required=True)
    ap.add_argument("--output_dir", required=True)
    ap.add_argument("--init_ckpt", default="")
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--epochs", type=int, default=200)
    ap.add_argument("--batch_size", type=int, default=8)
    ap.add_argument("--num_negatives", type=int, default=3)
    ap.add_argument("--max_anchors", type=int, default=0)
    ap.add_argument("--max_seq_len", type=int, default=120)
    ap.add_argument("--val_split", type=float, default=0.1)
    ap.add_argument("--lr", type=float, default=1e-4)
    ap.add_argument("--weight_decay", type=float, default=0.01)
    ap.add_argument("--warmup_ratio", type=float, default=0.05)
    ap.add_argument("--warmup_steps", type=int, default=0)
    ap.add_argument("--min_lr_ratio", type=float, default=0.1)
    ap.add_argument("--esm_proj_dim", type=int, default=64)
    ap.add_argument("--esm_gate_init", type=float, default=0.1)
    ap.add_argument("--esm_gate_max", type=float, default=0.3)
    ap.add_argument("--dna_emb_dim", type=int, default=32)
    ap.add_argument("--dna_hidden_dim", type=int, default=64)
    ap.add_argument("--dna_fold_proj_dim", type=int, default=16)
    ap.add_argument("--disable_folding_features", action="store_true")
    ap.add_argument("--head_dropout", type=float, default=0.15)
    ap.add_argument("--lambda_spec", type=float, default=1.0)
    ap.add_argument("--lambda_seq", type=float, default=0.8)
    ap.add_argument("--lambda_rank", type=float, default=1.0)
    ap.add_argument("--margin", type=float, default=0.2)
    ap.add_argument("--rank_loss", choices=["softplus", "hinge"], default="softplus")
    ap.add_argument("--hardness_weight", type=float, default=0.6)
    ap.add_argument("--neg_target_alpha", type=float, default=0.25)
    ap.add_argument("--neg_target_max", type=float, default=0.40)
    ap.add_argument("--margin_adapt_by_hardness", type=float, default=0.5)
    ap.add_argument("--margin_floor_ratio", type=float, default=0.35)
    ap.add_argument("--label_smoothing_cls", type=float, default=0.02)
    ap.add_argument("--label_smoothing_seq", type=float, default=0.05)
    ap.add_argument("--lock_feature_scale", type=float, default=1.0)
    ap.add_argument("--esm_feature_scale", type=float, default=0.35)
    ap.add_argument("--grad_accum_steps", type=int, default=2)
    ap.add_argument("--max_grad_norm", type=float, default=1.0)
    ap.add_argument("--metric_seq_penalty", type=float, default=0.05)
    ap.add_argument("--metric_min_delta", type=float, default=1e-4)
    ap.add_argument("--early_stop_patience", type=int, default=30)
    ap.add_argument("--early_stop_start", type=int, default=20)
    ap.add_argument("--use_amp", action="store_true")
    ap.add_argument("--num_workers", type=int, default=8)
    ap.add_argument("--prefetch_factor", type=int, default=4)
    ap.add_argument("--log_interval", type=int, default=100)
    ap.add_argument("--disable_tqdm", action="store_true")
    ap.add_argument("--clear_cuda_cache_every", type=int, default=1)
    ap.add_argument("--force_cpu", action="store_true")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()
    run(args)


if __name__ == "__main__":
    main()
