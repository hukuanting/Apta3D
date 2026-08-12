from __future__ import annotations

import random
from pathlib import Path
from typing import Any

import pandas as pd
import torch
from torch.utils.data import Dataset

BASE_VOCAB = {
    "<pad>": 0,
    "A": 1,
    "C": 2,
    "G": 3,
    "T": 4,
    "N": 5,
    "<mask>": 6,
}
BASE_ID_TO_TOKEN = {v: k for k, v in BASE_VOCAB.items()}


def clean_dna_sequence(seq: str) -> str:
    seq = str(seq or "").strip().upper().replace("U", "T")
    return "".join(ch if ch in {"A", "C", "G", "T"} else "N" for ch in seq)


def encode_base_tokens(seq: str) -> list[int]:
    seq = clean_dna_sequence(seq)
    return [BASE_VOCAB.get(ch, BASE_VOCAB["N"]) for ch in seq]


def decode_base_tokens(tokens: list[int] | torch.Tensor) -> str:
    if isinstance(tokens, torch.Tensor):
        values = tokens.detach().cpu().tolist()
    else:
        values = list(tokens)
    out: list[str] = []
    for token_id in values:
        token = BASE_ID_TO_TOKEN.get(int(token_id), "")
        if token in {"A", "C", "G", "T", "N"}:
            out.append(token)
    return "".join(out)


def seq_len_to_bin(seq_len: int, bin_size: int = 5, min_len: int = 15, n_bins: int = 14) -> int:
    if seq_len <= 0:
        return 0
    idx = max(0, (int(seq_len) - min_len) // bin_size) + 1
    return min(idx, n_bins)


class DiffusionGeneratorDataset(Dataset):
    """Loads existing site graph rows for masked discrete diffusion training.

    The prototype uses graph tensors already produced by the main pipeline and
    keeps the target as raw base tokens without BOS/EOS. This makes the
    denoising objective independent of autoregressive teacher forcing.
    """

    def __init__(
        self,
        metadata_path: str | Path,
        min_seq_len: int = 15,
        max_seq_len: int = 80,
        max_rows: int = 0,
        seed: int = 42,
    ) -> None:
        path = Path(metadata_path)
        if not path.exists():
            raise FileNotFoundError(f"metadata not found: {path}")
        df = pd.read_parquet(path).copy()
        if "graph_path" not in df.columns:
            raise KeyError("metadata is missing graph_path")
        seq_col = "aptamer_sequence_model" if "aptamer_sequence_model" in df.columns else "dna_sequence"
        if seq_col not in df.columns:
            raise KeyError("metadata needs aptamer_sequence_model or dna_sequence")

        graph_dir = path.parent / "graphs"

        def _resolve_graph_path(row: pd.Series) -> str:
            direct = Path(str(row.get("graph_path", "")))
            if direct.exists():
                return str(direct)
            sample_id = str(row.get("sample_id", "") or "").strip()
            if sample_id:
                local = graph_dir / f"{sample_id}.pt"
                if local.exists():
                    return str(local)
            return ""

        df["_sequence"] = df[seq_col].map(clean_dna_sequence)
        df["_seq_len"] = df["_sequence"].str.len()
        df = df[df["graph_path"].astype(str).ne("")].copy()
        df["_resolved_graph_path"] = df.apply(_resolve_graph_path, axis=1)
        df = df[(df["_seq_len"] >= int(min_seq_len)) & (df["_seq_len"] <= int(max_seq_len))].copy()
        df = df[df["_resolved_graph_path"].astype(str).ne("")].copy()
        if max_rows and int(max_rows) > 0 and len(df) > int(max_rows):
            df = df.sample(n=int(max_rows), random_state=int(seed)).copy()
        self.df = df.reset_index(drop=True)
        self.min_seq_len = int(min_seq_len)
        self.max_seq_len = int(max_seq_len)
        self.rng = random.Random(seed)

    def __len__(self) -> int:
        return len(self.df)

    def __getitem__(self, idx: int) -> dict[str, Any]:
        row = self.df.iloc[int(idx)]
        graph = torch.load(str(row["_resolved_graph_path"]), map_location="cpu", weights_only=True)
        seq = str(row["_sequence"])
        tokens = encode_base_tokens(seq)
        return {
            "sample_id": str(row.get("sample_id", "")),
            "record_id": str(row.get("record_id", "")),
            "sequence": seq,
            "tokens": tokens,
            "length_bin": seq_len_to_bin(len(seq)),
            "graph": graph,
        }


def _pad_token_lists(token_lists: list[list[int]]) -> tuple[torch.Tensor, torch.Tensor]:
    max_len = max((len(x) for x in token_lists), default=1)
    tokens = torch.zeros((len(token_lists), max_len), dtype=torch.long)
    mask = torch.zeros((len(token_lists), max_len), dtype=torch.bool)
    for i, values in enumerate(token_lists):
        if not values:
            continue
        n = len(values)
        tokens[i, :n] = torch.tensor(values, dtype=torch.long)
        mask[i, :n] = True
    return tokens, mask


def _pad_graph_nodes(graphs: list[dict[str, Any]], max_nodes: int) -> dict[str, torch.Tensor]:
    node_counts = [int(g["x_lock"].size(0)) for g in graphs]
    keep_nodes = [min(n, int(max_nodes)) for n in node_counts]
    batch = len(graphs)
    lock_dim = int(graphs[0]["x_lock"].size(1))
    esm_dim = int(graphs[0]["x_esm"].size(1)) if "x_esm" in graphs[0] else 0
    n_max = max(1, max(keep_nodes, default=1))

    x_lock = torch.zeros((batch, n_max, lock_dim), dtype=torch.float32)
    x_esm = torch.zeros((batch, n_max, esm_dim), dtype=torch.float32)
    pos = torch.zeros((batch, n_max, 3), dtype=torch.float32)
    node_mask = torch.zeros((batch, n_max), dtype=torch.bool)

    for i, graph in enumerate(graphs):
        n = keep_nodes[i]
        if n <= 0:
            continue
        x_lock[i, :n] = graph["x_lock"][:n].float()
        if esm_dim > 0 and "x_esm" in graph:
            x_esm[i, :n] = graph["x_esm"][:n].float()
        pos[i, :n] = graph["pos"][:n].float()
        node_mask[i, :n] = True

    return {
        "x_lock": x_lock,
        "x_esm": x_esm,
        "pos": pos,
        "node_mask": node_mask,
    }


def collate_diffusion_batch(batch_items: list[dict[str, Any]], site_max_nodes: int = 128) -> dict[str, Any]:
    tokens, token_mask = _pad_token_lists([b["tokens"] for b in batch_items])
    graph_batch = _pad_graph_nodes([b["graph"] for b in batch_items], max_nodes=int(site_max_nodes))
    return {
        "tokens": tokens,
        "token_mask": token_mask,
        "length_bin": torch.tensor([b["length_bin"] for b in batch_items], dtype=torch.long),
        "site": graph_batch,
        "sequence": [b["sequence"] for b in batch_items],
        "sample_id": [b["sample_id"] for b in batch_items],
    }
