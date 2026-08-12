from __future__ import annotations

import argparse
import json
import random
from functools import partial

import numpy as np
import torch
from torch.utils.data import DataLoader

from .config import DiffusionDataConfig, DiffusionModelConfig, DiffusionTrainingConfig
from .data import DiffusionGeneratorDataset, collate_diffusion_batch, decode_base_tokens
from .model import SiteConditionedDiffusionDenoiser, sample_tokens


def _seed_everything(seed: int) -> None:
    random.seed(int(seed))
    np.random.seed(int(seed))
    torch.manual_seed(int(seed))
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(int(seed))


def _to_device(batch: dict, device: torch.device) -> dict:
    site = {k: v.to(device) for k, v in batch["site"].items()}
    return {
        **batch,
        "tokens": batch["tokens"].to(device),
        "token_mask": batch["token_mask"].to(device),
        "length_bin": batch["length_bin"].to(device),
        "site": site,
    }


def run_smoke(data_cfg: DiffusionDataConfig, model_cfg: DiffusionModelConfig, train_cfg: DiffusionTrainingConfig) -> dict:
    _seed_everything(train_cfg.seed)
    device = torch.device("cuda" if train_cfg.device == "cuda" and torch.cuda.is_available() else train_cfg.device)
    dataset = DiffusionGeneratorDataset(
        metadata_path=data_cfg.metadata_path,
        min_seq_len=data_cfg.min_seq_len,
        max_seq_len=data_cfg.max_seq_len,
        max_rows=data_cfg.max_rows,
        seed=data_cfg.seed,
    )
    if len(dataset) < 1:
        raise RuntimeError("no rows available for diffusion smoke training")

    loader = DataLoader(
        dataset,
        batch_size=train_cfg.batch_size,
        shuffle=True,
        num_workers=0,
        collate_fn=partial(collate_diffusion_batch, site_max_nodes=data_cfg.site_max_nodes),
    )
    model_cfg.max_seq_len = max(model_cfg.max_seq_len, data_cfg.max_seq_len)
    model = SiteConditionedDiffusionDenoiser(model_cfg).to(device)
    optim = torch.optim.AdamW(model.parameters(), lr=train_cfg.lr, weight_decay=train_cfg.weight_decay)

    history: list[dict] = []
    iterator = iter(loader)
    model.train()
    for step in range(1, int(train_cfg.steps) + 1):
        try:
            batch = next(iterator)
        except StopIteration:
            iterator = iter(loader)
            batch = next(iterator)
        batch = _to_device(batch, device)
        optim.zero_grad(set_to_none=True)
        loss, metrics = model.denoising_loss(
            clean_tokens=batch["tokens"],
            token_mask=batch["token_mask"],
            site=batch["site"],
            length_bin=batch["length_bin"],
        )
        loss.backward()
        grad_norm = torch.nn.utils.clip_grad_norm_(model.parameters(), float(train_cfg.grad_clip))
        optim.step()
        history.append(
            {
                "step": step,
                "loss": float(loss.detach().cpu()),
                "token_acc": float(metrics["token_acc"]),
                "corrupt_frac": float(metrics["corrupt_frac"]),
                "grad_norm": float(grad_norm.detach().cpu() if torch.is_tensor(grad_norm) else grad_norm),
            }
        )

    samples: list[str] = []
    if bool(train_cfg.sample_after_train):
        model.eval()
        batch0 = _to_device(next(iter(loader)), device)
        lengths = batch0["token_mask"].sum(dim=1).clamp(min=1)
        toks = sample_tokens(model, batch0["site"], lengths=lengths, temperature=0.9)
        samples = [decode_base_tokens(row) for row in toks[: min(4, toks.size(0))]]

    return {
        "dataset_rows": int(len(dataset)),
        "device": str(device),
        "model_parameters": int(sum(p.numel() for p in model.parameters())),
        "history": history,
        "samples": samples,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Smoke train the sandbox site-conditioned diffusion generator.")
    parser.add_argument("--metadata_path", default=DiffusionDataConfig.metadata_path)
    parser.add_argument("--max_rows", type=int, default=32)
    parser.add_argument("--batch_size", type=int, default=2)
    parser.add_argument("--steps", type=int, default=2)
    parser.add_argument("--site_max_nodes", type=int, default=64)
    parser.add_argument("--hidden_dim", type=int, default=128)
    parser.add_argument("--site_dim", type=int, default=128)
    parser.add_argument("--num_layers", type=int, default=2)
    parser.add_argument("--num_heads", type=int, default=4)
    parser.add_argument("--num_diffusion_steps", type=int, default=12)
    parser.add_argument("--device", default="cpu", choices=["cpu", "cuda"])
    args = parser.parse_args()

    data_cfg = DiffusionDataConfig(
        metadata_path=args.metadata_path,
        max_rows=args.max_rows,
        site_max_nodes=args.site_max_nodes,
    )
    model_cfg = DiffusionModelConfig(
        hidden_dim=args.hidden_dim,
        site_dim=args.site_dim,
        num_layers=args.num_layers,
        num_heads=args.num_heads,
        dim_feedforward=max(args.hidden_dim * 4, 128),
        num_diffusion_steps=args.num_diffusion_steps,
    )
    train_cfg = DiffusionTrainingConfig(
        batch_size=args.batch_size,
        steps=args.steps,
        device=args.device,
    )
    print(json.dumps(run_smoke(data_cfg, model_cfg, train_cfg), indent=2))


if __name__ == "__main__":
    main()

