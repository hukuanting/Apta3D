from __future__ import annotations

import random
from pathlib import Path
from typing import Any

import pandas as pd
import torch
from torch.utils.data import Dataset

from .collators import _build_protein_batch
from .generator_data import clean_dna_sequence


DIFFUSION_VOCAB = {
    "<pad>": 0,
    "A": 1,
    "C": 2,
    "G": 3,
    "T": 4,
    "N": 5,
    "<mask>": 6,
}
DIFFUSION_ID_TO_TOKEN = {v: k for k, v in DIFFUSION_VOCAB.items()}


def seq_len_to_diffusion_bin(seq_len: int, bin_size: int = 5, min_len: int = 15, n_bins: int = 14) -> int:
    if seq_len <= 0:
        return 0
    idx = max(0, (int(seq_len) - min_len) // bin_size) + 1
    return min(idx, n_bins)


def encode_diffusion_sequence(seq: str) -> list[int]:
    seq = clean_dna_sequence(seq)
    return [DIFFUSION_VOCAB.get(ch, DIFFUSION_VOCAB["N"]) for ch in seq]


def decode_diffusion_tokens(tokens: list[int] | torch.Tensor) -> str:
    if isinstance(tokens, torch.Tensor):
        values = tokens.detach().cpu().tolist()
    else:
        values = list(tokens)
    out: list[str] = []
    for token_id in values:
        token = DIFFUSION_ID_TO_TOKEN.get(int(token_id), "")
        if token in {"A", "C", "G", "T", "N"}:
            out.append(token)
    return "".join(out)


def _resolve_graph_path(row: pd.Series, metadata_dir: Path) -> str:
    raw = str(row.get("graph_path", "") or "").strip()
    if raw and raw not in {".", "./", ".\\"}:
        direct = Path(raw)
        candidates = [direct]
        if not direct.is_absolute():
            candidates.append(metadata_dir / direct)
        for candidate in candidates:
            if candidate.is_file():
                return str(candidate)
    sample_id = str(row.get("sample_id", "") or "").strip()
    if sample_id:
        local = metadata_dir / "graphs" / f"{sample_id}.pt"
        if local.is_file():
            return str(local)
    return ""


def _valid_graph_file(path_value: object) -> bool:
    raw = str(path_value or "").strip()
    return bool(raw) and raw not in {".", "./", ".\\"} and Path(raw).is_file()


class DiffusionGeneratorDataset(Dataset):
    def __init__(
        self,
        metadata: pd.DataFrame | str | Path,
        min_seq_len: int = 15,
        max_seq_len: int = 80,
        max_rows: int = 0,
        seed: int = 42,
    ) -> None:
        if isinstance(metadata, pd.DataFrame):
            df = metadata.copy()
            metadata_dir = Path(".")
        else:
            path = Path(metadata)
            if not path.exists():
                raise FileNotFoundError(f"metadata not found: {path}")
            df = pd.read_parquet(path).copy()
            metadata_dir = path.parent

        seq_col = "aptamer_sequence_model" if "aptamer_sequence_model" in df.columns else "dna_sequence"
        if seq_col not in df.columns:
            raise KeyError("metadata requires aptamer_sequence_model or dna_sequence")
        if "graph_path" not in df.columns:
            df["graph_path"] = ""

        df["_sequence"] = df[seq_col].map(clean_dna_sequence)
        df["_seq_len"] = df["_sequence"].str.len()
        if "_resolved_graph_path" not in df.columns:
            df["_resolved_graph_path"] = df.apply(lambda r: _resolve_graph_path(r, metadata_dir), axis=1)
        else:
            bad = ~df["_resolved_graph_path"].map(_valid_graph_file)
            if bool(bad.any()):
                df.loc[bad, "_resolved_graph_path"] = df.loc[bad].apply(
                    lambda r: _resolve_graph_path(r, metadata_dir),
                    axis=1,
                )
        df = df[df["_resolved_graph_path"].map(_valid_graph_file)].copy()
        df = df[(df["_seq_len"] >= int(min_seq_len)) & (df["_seq_len"] <= int(max_seq_len))].copy()
        if max_rows and int(max_rows) > 0 and len(df) > int(max_rows):
            df = df.sample(n=int(max_rows), random_state=int(seed)).copy()
        self.df = df.reset_index(drop=True)
        self.rng = random.Random(seed)

    def __len__(self) -> int:
        return len(self.df)

    def __getitem__(self, idx: int) -> dict[str, Any]:
        row = self.df.iloc[int(idx)]
        graph = torch.load(str(row["_resolved_graph_path"]), map_location="cpu", weights_only=True)
        seq = str(row["_sequence"])
        sample_weight = 1.0
        try:
            sample_weight *= float(row.get("source_weight", 1.0))
        except Exception:
            sample_weight = 1.0
        return {
            "sample_id": str(row.get("sample_id", "")),
            "record_id": str(row.get("record_id", "")),
            "source": str(row.get("source", "")),
            "sequence": seq,
            "tokens": encode_diffusion_sequence(seq),
            "length_bin": seq_len_to_diffusion_bin(len(seq)),
            "sample_weight": float(sample_weight),
            "graph": graph,
        }


def _pad_token_lists(token_lists: list[list[int]], pad_token_id: int = 0) -> tuple[torch.Tensor, torch.Tensor]:
    max_len = max((len(values) for values in token_lists), default=1)
    tokens = torch.full((len(token_lists), max_len), int(pad_token_id), dtype=torch.long)
    mask = torch.zeros((len(token_lists), max_len), dtype=torch.bool)
    for idx, values in enumerate(token_lists):
        if not values:
            continue
        n = len(values)
        tokens[idx, :n] = torch.tensor(values, dtype=torch.long)
        mask[idx, :n] = True
    return tokens, mask


def pad_raw_site_graphs(graphs: list[dict[str, Any]], max_nodes: int = 128) -> dict[str, torch.Tensor]:
    if not graphs:
        return {
            "x_lock": torch.zeros((0, 1, 33), dtype=torch.float32),
            "x_esm": torch.zeros((0, 1, 64), dtype=torch.float32),
            "pos": torch.zeros((0, 1, 3), dtype=torch.float32),
            "node_mask": torch.zeros((0, 1), dtype=torch.bool),
        }
    node_counts = [int(g.get("x_lock", g.get("x")).size(0)) for g in graphs]
    keep_counts = [min(n, int(max_nodes)) for n in node_counts]
    n_max = max(1, max(keep_counts, default=1))
    lock_dim = int(graphs[0].get("x_lock", graphs[0].get("x")).size(1))
    esm_dim = int(graphs[0].get("x_esm", torch.zeros((1, 0))).size(1))
    batch = len(graphs)

    x_lock = torch.zeros((batch, n_max, lock_dim), dtype=torch.float32)
    x_esm = torch.zeros((batch, n_max, esm_dim), dtype=torch.float32)
    pos = torch.zeros((batch, n_max, 3), dtype=torch.float32)
    node_mask = torch.zeros((batch, n_max), dtype=torch.bool)
    for idx, graph in enumerate(graphs):
        n = keep_counts[idx]
        if n <= 0:
            continue
        lock = graph.get("x_lock", graph.get("x")).float()
        esm = graph.get("x_esm", torch.zeros((lock.size(0), 0), dtype=torch.float32)).float()
        x_lock[idx, :n] = lock[:n]
        if esm_dim > 0:
            x_esm[idx, :n] = esm[:n]
        pos[idx, :n] = graph["pos"][:n].float()
        node_mask[idx, :n] = True
    return {"x_lock": x_lock, "x_esm": x_esm, "pos": pos, "node_mask": node_mask}


def collate_diffusion_generator(
    batch_items: list[dict[str, Any]],
    site_max_nodes: int = 128,
    include_graph: bool = True,
    include_raw_site: bool = True,
    keep_graphs: bool = True,
) -> dict[str, Any]:
    tokens, token_mask = _pad_token_lists([b["tokens"] for b in batch_items], pad_token_id=DIFFUSION_VOCAB["<pad>"])
    graphs = [b["graph"] for b in batch_items]
    out = {
        "tokens": tokens,
        "token_mask": token_mask,
        "length_bin": torch.tensor([b["length_bin"] for b in batch_items], dtype=torch.long),
        "sample_weight": torch.tensor([float(b["sample_weight"]) for b in batch_items], dtype=torch.float32),
        "sequence": [b["sequence"] for b in batch_items],
        "sample_id": [b["sample_id"] for b in batch_items],
        "record_id": [b["record_id"] for b in batch_items],
        "source": [b["source"] for b in batch_items],
    }
    if include_graph:
        out["graph"] = _build_protein_batch(graphs)
    if include_raw_site:
        out["raw_site"] = pad_raw_site_graphs(graphs, max_nodes=int(site_max_nodes))
    if keep_graphs:
        out["graphs"] = graphs
    return out
