from __future__ import annotations

from pathlib import Path
from typing import Iterable

import pandas as pd
import torch

from scripts.modeling.config.model_config import FinetuneRunConfig, PretrainRunConfig
from scripts.modeling.models.dual_tower import DualTowerModel
from scripts.modeling.utils.checkpoint import load_checkpoint, restore_models


XLOCK_FEATURE_NAMES = [
    "AA_ALA", "AA_ARG", "AA_ASN", "AA_ASP", "AA_CYS",
    "AA_GLN", "AA_GLU", "AA_GLY", "AA_HIS", "AA_ILE",
    "AA_LEU", "AA_LYS", "AA_MET", "AA_PHE", "AA_PRO",
    "AA_SER", "AA_THR", "AA_TRP", "AA_TYR", "AA_VAL",
    "Charge", "Hydrophobicity", "H-bond Donor", "H-bond Acceptor",
    "Aromaticity", "SASA (norm)", "Surface Exposure",
    "B-factor (norm)", "Pocketness", "Planarity", "Linearity",
    "Curvature", "Density",
]


def resolve_dataset_path(dataset_path: str | Path) -> Path:
    requested = Path(dataset_path)
    if (requested / "metadata.parquet").exists():
        return requested
    fallbacks = [
        Path("data/finetune/finetune_feature_dataset_per_site"),
        Path("data/artifacts/generated/finetune_feature_dataset_per_site"),
    ]
    for path in fallbacks:
        if (path / "metadata.parquet").exists():
            print(f"[xai] dataset_path {requested} not found; using {path}")
            return path
    raise FileNotFoundError(f"No metadata.parquet found at {requested} or known fallback paths.")


def _resolve_graph_path(path_value: str, dataset_root: Path) -> Path:
    raw = Path(str(path_value))
    if raw.exists():
        return raw
    candidate = dataset_root / "graphs" / raw.name
    if candidate.exists():
        return candidate
    candidate = Path("data/finetune/finetune_feature_dataset_per_site/graphs") / raw.name
    if candidate.exists():
        return candidate
    candidate = Path("data/artifacts/generated/finetune_feature_dataset_per_site/graphs") / raw.name
    if candidate.exists():
        return candidate
    raise FileNotFoundError(f"Graph file not found for metadata graph_path={path_value!r}")


def load_all_graph_rows(dataset_path: str | Path) -> tuple[pd.DataFrame, list[dict]]:
    dataset_root = resolve_dataset_path(dataset_path)
    metadata_path = dataset_root / "metadata.parquet"
    df = pd.read_parquet(metadata_path).copy()
    if "graph_path" not in df.columns:
        raise RuntimeError(f"{metadata_path} is missing required graph_path column.")
    df = df[df["graph_path"].astype(str).ne("")].reset_index(drop=True)
    graphs: list[dict] = []
    kept_rows = []
    for _, row in df.iterrows():
        try:
            graph_path = _resolve_graph_path(str(row["graph_path"]), dataset_root)
        except FileNotFoundError:
            continue
        graph = torch.load(str(graph_path), map_location="cpu", weights_only=False)
        graphs.append(graph)
        kept = row.copy()
        kept["graph_path"] = str(graph_path)
        kept_rows.append(kept)
    if not graphs:
        raise RuntimeError(f"No loadable graph_path entries found in {metadata_path}.")
    return pd.DataFrame(kept_rows).reset_index(drop=True), graphs


def load_all_graphs(dataset_path: str | Path) -> list[dict]:
    _, graphs = load_all_graph_rows(dataset_path)
    return graphs


def load_dual_tower(checkpoint: str | Path, device: torch.device) -> DualTowerModel:
    ckpt = load_checkpoint(checkpoint, device)
    if not ckpt:
        raise FileNotFoundError(f"Unable to load scorer checkpoint: {checkpoint}")
    cfg_dict = ckpt.get("config", {})
    cfg = FinetuneRunConfig.from_dict(cfg_dict) if ("training_stage" in cfg_dict or "feature_dir" in cfg_dict) else PretrainRunConfig.from_dict(cfg_dict)
    model = DualTowerModel(cfg.protein, cfg.dna, cfg.heads).to(device)
    restore_models(
        ckpt,
        protein_tower=model.protein_tower,
        dna_tower=model.dna_tower,
        compat_head=model.compat_head,
        kd_head=model.kd_head,
        struct_head=model.struct_head,
        seq_map_site_proj=model.seq_map_site_proj,
        seq_map_key_proj=model.seq_map_key_proj,
        strict=True,
    )
    model.eval()
    return model


def graph_to_protein_dict(graph: dict) -> dict:
    x_lock = graph.get("x_lock", graph.get("x")).float()
    x_esm = graph.get("x_esm", torch.zeros((x_lock.size(0), 0), dtype=torch.float32)).float()
    if x_esm.ndim == 1:
        x_esm = x_esm.unsqueeze(-1)
    return {
        "x_lock": x_lock,
        "x_esm": x_esm,
        "pos": graph.get("pos", torch.zeros((x_lock.size(0), 3), dtype=torch.float32)).float(),
        "edge_index": graph.get("edge_index", torch.zeros((2, 0), dtype=torch.long)).long(),
        "edge_attr": graph.get("edge_attr", torch.zeros((graph.get("edge_index", torch.zeros((2, 0))).shape[1], 45), dtype=torch.float32)).float(),
    }

