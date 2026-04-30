import argparse
import math
from dataclasses import asdict
from pathlib import Path
import sys

import torch
import torch.nn as nn
from torch.optim import AdamW
from torch.optim.lr_scheduler import LambdaLR
from torch.utils.data import DataLoader, random_split
from tqdm.auto import tqdm

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.modeling.config import PretrainConfig, NUCLEIC_ACID_VOCAB
from scripts.modeling.core_models import AptaGen3D
from scripts.modeling.pretrain_structural_losses import DNAStructureLoss
from scripts.modeling.pretrain_v1.dataset import PretrainV1Dataset, collate_pretrain_v1


class ContactHead(nn.Module):
    def __init__(self, hidden_dim: int):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Linear(hidden_dim // 2, 1),
        )

    def forward(self, pooled_repr):
        return self.net(pooled_repr).squeeze(-1)


class ESMProjectionGate(nn.Module):
    def __init__(self, lock_dim: int, esm_in_dim: int, esm_proj_dim: int, gate_init: float, gate_max: float):
        super().__init__()
        self.lock_dim = int(lock_dim)
        self.esm_in_dim = int(esm_in_dim)
        self.esm_proj_dim = int(max(0, esm_proj_dim))
        self.gate_max = float(max(1e-6, gate_max))
        init_ratio = min(max(gate_init / self.gate_max, 1e-6), 1 - 1e-6)
        self.alpha_logit = nn.Parameter(torch.tensor(math.log(init_ratio / (1.0 - init_ratio)), dtype=torch.float32))
        self.esm_proj = None
        if self.esm_in_dim > 0 and self.esm_proj_dim > 0:
            self.esm_proj = nn.Linear(self.esm_in_dim, self.esm_proj_dim)

    def gate_value(self):
        return torch.sigmoid(self.alpha_logit) * self.gate_max

    def forward(self, x_lock: torch.Tensor, x_esm: torch.Tensor):
        if self.esm_proj is None:
            if self.esm_proj_dim > 0:
                z = torch.zeros((x_lock.size(0), self.esm_proj_dim), dtype=x_lock.dtype, device=x_lock.device)
                return torch.cat([x_lock, z], dim=-1)
            return x_lock
        alpha = self.gate_value()
        esm_h = self.esm_proj(x_esm)
        return torch.cat([x_lock, alpha * esm_h], dim=-1)


def run(args):
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    if device.type == "cuda":
        torch.backends.cudnn.benchmark = True
        torch.backends.cuda.matmul.allow_tf32 = True
    print(f"[INIT] device={device} num_workers={args.num_workers}")

    ds = PretrainV1Dataset(args.dataset_root, max_seq_len=args.max_seq_len, rotation_aug=args.rotation_aug)
    n_val = max(1, int(len(ds) * args.val_split))
    n_train = max(1, len(ds) - n_val)
    ds_train, ds_val = random_split(ds, [n_train, n_val], generator=torch.Generator().manual_seed(args.seed))

    loader_workers = max(0, int(args.num_workers))
    loader_kwargs = {
        "num_workers": loader_workers,
        "pin_memory": bool(device.type == "cuda"),
        "persistent_workers": bool(loader_workers > 0),
        "collate_fn": collate_pretrain_v1,
    }
    if loader_workers > 0:
        loader_kwargs["prefetch_factor"] = max(2, int(args.prefetch_factor))
    train_loader = DataLoader(ds_train, batch_size=args.batch_size, shuffle=True, **loader_kwargs)
    val_loader = DataLoader(ds_val, batch_size=args.batch_size, shuffle=False, **loader_kwargs)

    # Infer input dim from first sample graph.
    sample0 = ds[0]
    lock_dim_data = int(sample0["x_lock"].size(1))
    esm_in_dim_data = int(sample0["x_esm"].size(1))
    esm_proj_dim = int(max(0, args.esm_proj_dim if esm_in_dim_data > 0 else 0))
    fused_dim = lock_dim_data + esm_proj_dim if esm_proj_dim > 0 else lock_dim_data

    cfg = PretrainConfig()
    cfg.atom_feature_dim = fused_dim
    cfg.edge_dim = int(sample0["edge_attr"].size(1)) if sample0["edge_attr"].ndim == 2 else cfg.edge_dim
    cfg.max_seq_len = args.max_seq_len

    model = AptaGen3D(cfg).to(device)
    contact_head = ContactHead(cfg.hidden_dim).to(device)
    esm_gate = ESMProjectionGate(
        lock_dim=lock_dim_data,
        esm_in_dim=esm_in_dim_data,
        esm_proj_dim=esm_proj_dim,
        gate_init=args.esm_gate_init,
        gate_max=args.esm_gate_max,
    ).to(device)

    struct_loss = DNAStructureLoss(
        lambda_seq=1.0,
        lambda_dist=args.lambda_struct,
        lambda_coord=0.0,
        ignore_index=NUCLEIC_ACID_VOCAB["<pad>"],
        use_distance_loss=True,
        use_coord_loss=False,
    )
    bce = nn.BCEWithLogitsLoss()

    optim = AdamW(
        list(model.parameters()) + list(contact_head.parameters()) + list(esm_gate.parameters()),
        lr=args.lr,
        weight_decay=args.weight_decay,
    )
    total_updates = max(1, math.ceil(len(train_loader) / max(1, args.grad_accum_steps)) * args.epochs)
    warmup_updates = max(1, int(total_updates * args.warmup_ratio))

    def _lr_lambda(step_idx: int):
        if step_idx < warmup_updates:
            return float(step_idx + 1) / float(warmup_updates)
        progress = (step_idx - warmup_updates) / max(1, total_updates - warmup_updates)
        cosine = 0.5 * (1.0 + math.cos(math.pi * progress))
        return args.min_lr_ratio + (1.0 - args.min_lr_ratio) * cosine

    scheduler = LambdaLR(optim, lr_lambda=_lr_lambda)
    use_amp = bool(args.use_amp and device.type == "cuda")
    try:
        scaler = torch.amp.GradScaler("cuda", enabled=use_amp)
    except TypeError:
        scaler = torch.cuda.amp.GradScaler(enabled=use_amp)

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "config.json").write_text(str(asdict(cfg)), encoding="utf-8")

    best_val = float("inf")
    no_improve_epochs = 0
    start_epoch = 1

    if args.resume:
        ckpt_path = Path(args.resume_checkpoint) if args.resume_checkpoint else (out_dir / "latest.pt")
        if not ckpt_path.exists():
            raise FileNotFoundError(f"--resume requested but checkpoint not found: {ckpt_path}")
        ckpt = torch.load(ckpt_path, map_location=device, weights_only=False)
        model.load_state_dict(ckpt["model_state_dict"])
        contact_head.load_state_dict(ckpt["contact_head_state_dict"])
        if "esm_gate_state_dict" in ckpt:
            esm_gate.load_state_dict(ckpt["esm_gate_state_dict"])
        if "optimizer_state_dict" in ckpt:
            optim.load_state_dict(ckpt["optimizer_state_dict"])
        loaded_lrs = [float(pg.get("lr", 0.0)) for pg in optim.param_groups]
        lr_floor = max(args.lr * args.min_lr_ratio * args.resume_lr_floor_ratio, 1e-10)
        bad_resume_lr = max(loaded_lrs) < lr_floor
        if bad_resume_lr:
            print(
                f"[RESUME][SAFEGUARD] detected too-low lr={max(loaded_lrs):.3e} "
                f"(floor={lr_floor:.3e}); reset optimizer lr to args.lr={args.lr:.3e} "
                f"and reinitialize scheduler."
            )
            for pg in optim.param_groups:
                pg["lr"] = args.lr
            scheduler = LambdaLR(optim, lr_lambda=_lr_lambda)
        else:
            if "scheduler_state_dict" in ckpt:
                scheduler.load_state_dict(ckpt["scheduler_state_dict"])
        if "scaler_state_dict" in ckpt:
            scaler.load_state_dict(ckpt["scaler_state_dict"])
        best_val = float(ckpt.get("best_val", ckpt.get("val_loss", float("inf"))))
        start_epoch = int(ckpt.get("epoch", 0)) + 1
        print(
            f"[RESUME] checkpoint={ckpt_path} start_epoch={start_epoch} "
            f"best_val={best_val:.4f} lr={optim.param_groups[0]['lr']:.3e}"
        )
        if start_epoch > args.epochs:
            print(f"[OK] resume checkpoint already reached target epochs ({args.epochs}); nothing to train.")
            return

    lock_dim = args.lock_feature_dim if args.lock_feature_dim > 0 else min(31, lock_dim_data)

    def _prepare_fused_x(x_lock_in: torch.Tensor, x_esm_in: torch.Tensor) -> torch.Tensor:
        x_lock_scaled = x_lock_in * args.lock_feature_scale
        if x_esm_in.size(1) > 0:
            x_esm_scaled = x_esm_in * args.esm_feature_scale
        else:
            x_esm_scaled = x_esm_in
        return esm_gate(x_lock_scaled, x_esm_scaled)

    for epoch in range(start_epoch, args.epochs + 1):
        model.train()
        contact_head.train()
        esm_gate.train()
        freeze_esm = epoch <= args.freeze_esm_epochs
        if esm_gate.esm_proj is not None:
            for p in esm_gate.esm_proj.parameters():
                p.requires_grad = not freeze_esm
        esm_gate.alpha_logit.requires_grad = not freeze_esm
        train_loss = 0.0
        train_steps = 0
        optim.zero_grad(set_to_none=True)

        train_iter = tqdm(
            train_loader,
            desc=f"train e{epoch}",
            leave=False,
            dynamic_ncols=True,
        )
        for step_idx, batch in enumerate(train_iter, start=1):
            x_lock = batch["x_lock"].to(device)
            x_esm = batch["x_esm"].to(device)
            x = _prepare_fused_x(x_lock, x_esm)
            edge_index = batch["edge_index"].to(device)
            edge_attr = batch["edge_attr"].to(device)
            graph_batch = batch["batch"].to(device)
            dna_tokens = batch["dna_tokens"].to(device)
            dna_mask = batch["dna_padding_mask"].to(device)
            dna_pos = batch["dna_pos"].to(device)
            has_struct = batch["has_dna_structure"].to(device)
            contact_target = batch["contact_target"].to(device)

            inp = dna_tokens[:, :-1]
            tgt = dna_tokens[:, 1:]

            try:
                autocast_ctx = torch.amp.autocast("cuda", enabled=use_amp)
            except TypeError:
                autocast_ctx = torch.cuda.amp.autocast(enabled=use_amp)
            with autocast_ctx:
                # Expose protein representation to compute L_contact_global.
                prot_repr, prot_mask = model.protein_encoder(x, edge_index, graph_batch, edge_attr=edge_attr)
                logits, pred_pos = model.decoder(inp, prot_repr, tgt_padding_mask=dna_mask[:, :-1], protein_padding_mask=prot_mask)

                loss_dict = struct_loss(
                    logits=logits,
                    target_seq=tgt,
                    pred_pos=pred_pos,
                    target_pos=dna_pos[:, 1:],
                    has_structure=has_struct,
                )
                loss_core = loss_dict["total_loss"]

                pooled = (prot_repr * prot_mask.unsqueeze(-1).float()).sum(dim=1) / prot_mask.sum(dim=1, keepdim=True).clamp(min=1)
                contact_logit = contact_head(pooled)
                loss_contact = bce(contact_logit, contact_target)

                loss = loss_core + args.lambda_contact * loss_contact
                loss = loss / max(1, args.grad_accum_steps)

            scaler.scale(loss).backward()
            do_step = (step_idx % max(1, args.grad_accum_steps) == 0) or (step_idx == len(train_loader))
            if do_step:
                scaler.unscale_(optim)
                torch.nn.utils.clip_grad_norm_(
                    list(model.parameters()) + list(contact_head.parameters()) + list(esm_gate.parameters()),
                    args.max_grad_norm,
                )
                prev_scale = float(scaler.get_scale()) if use_amp else 1.0
                scaler.step(optim)
                scaler.update()
                curr_scale = float(scaler.get_scale()) if use_amp else 1.0
                # In AMP, optimizer step is skipped on overflow (scale decreases).
                # Advance scheduler only when a real optimizer step happened.
                if (not use_amp) or (curr_scale >= prev_scale):
                    scheduler.step()
                optim.zero_grad(set_to_none=True)
                train_steps += 1
            train_loss += float(loss.item()) * max(1, args.grad_accum_steps)
            if step_idx % max(1, args.log_every_steps) == 0:
                train_iter.set_postfix(
                    loss=f"{(train_loss / step_idx):.4f}",
                    lr=f"{optim.param_groups[0]['lr']:.2e}",
                    gate=f"{float(esm_gate.gate_value().detach().cpu()):.3f}",
                )

        train_loss /= max(1, len(train_loader))

        model.eval()
        contact_head.eval()
        esm_gate.eval()
        val_loss = 0.0
        with torch.no_grad():
            val_iter = tqdm(
                val_loader,
                desc=f"val   e{epoch}",
                leave=False,
                dynamic_ncols=True,
            )
            for batch in val_iter:
                x_lock = batch["x_lock"].to(device)
                x_esm = batch["x_esm"].to(device)
                x = _prepare_fused_x(x_lock, x_esm)
                edge_index = batch["edge_index"].to(device)
                edge_attr = batch["edge_attr"].to(device)
                graph_batch = batch["batch"].to(device)
                dna_tokens = batch["dna_tokens"].to(device)
                dna_mask = batch["dna_padding_mask"].to(device)
                dna_pos = batch["dna_pos"].to(device)
                has_struct = batch["has_dna_structure"].to(device)
                contact_target = batch["contact_target"].to(device)

                inp = dna_tokens[:, :-1]
                tgt = dna_tokens[:, 1:]

                prot_repr, prot_mask = model.protein_encoder(x, edge_index, graph_batch, edge_attr=edge_attr)
                logits, pred_pos = model.decoder(inp, prot_repr, tgt_padding_mask=dna_mask[:, :-1], protein_padding_mask=prot_mask)
                loss_dict = struct_loss(
                    logits=logits,
                    target_seq=tgt,
                    pred_pos=pred_pos,
                    target_pos=dna_pos[:, 1:],
                    has_structure=has_struct,
                )
                loss_core = loss_dict["total_loss"]
                pooled = (prot_repr * prot_mask.unsqueeze(-1).float()).sum(dim=1) / prot_mask.sum(dim=1, keepdim=True).clamp(min=1)
                contact_logit = contact_head(pooled)
                loss_contact = bce(contact_logit, contact_target)
                loss = loss_core + args.lambda_contact * loss_contact
                val_loss += float(loss.item())
                val_iter.set_postfix(loss=f"{val_loss / max(1, len(val_iter)):.4f}")

        val_loss /= max(1, len(val_loader))
        current_lr = optim.param_groups[0]["lr"]
        print(
            f"[epoch {epoch}] train={train_loss:.4f} val={val_loss:.4f} "
            f"esm_gate={float(esm_gate.gate_value().detach().cpu()):.4f} "
            f"freeze_esm={int(freeze_esm)} lr={current_lr:.2e} upd={train_steps}"
        )

        latest = {
            "epoch": epoch,
            "model_state_dict": model.state_dict(),
            "contact_head_state_dict": contact_head.state_dict(),
            "optimizer_state_dict": optim.state_dict(),
            "scheduler_state_dict": scheduler.state_dict(),
            "scaler_state_dict": scaler.state_dict(),
            "val_loss": val_loss,
            "best_val": best_val,
            "atom_feature_dim": cfg.atom_feature_dim,
            "esm_gate_state_dict": esm_gate.state_dict(),
        }
        torch.save(latest, out_dir / "latest.pt")
        improved = val_loss < (best_val - args.early_stop_min_delta)
        if improved:
            best_val = val_loss
            no_improve_epochs = 0
            torch.save(latest, out_dir / "best.pt")
            print(f"[BEST] epoch={epoch} val={val_loss:.4f}")
        else:
            no_improve_epochs += 1

        if epoch >= args.early_stop_start_epoch and no_improve_epochs >= args.early_stop_patience:
            print(
                f"[EARLY_STOP] epoch={epoch} no_improve={no_improve_epochs} "
                f"patience={args.early_stop_patience} min_delta={args.early_stop_min_delta}"
            )
            break

    print(f"[OK] training complete; best_val={best_val:.4f}")


def main():
    ap = argparse.ArgumentParser(description="Rewrite pretrain_v1 trainer (Lock->Key global binding competence).")
    ap.add_argument("--dataset_root", required=True)
    ap.add_argument("--output_dir", default="checkpoints/pretrain_v1_rewrite")
    ap.add_argument("--epochs", type=int, default=2)
    ap.add_argument("--batch_size", type=int, default=4)
    ap.add_argument("--max_seq_len", type=int, default=150)
    ap.add_argument("--val_split", type=float, default=0.1)
    ap.add_argument("--lr", type=float, default=1e-4)
    ap.add_argument("--weight_decay", type=float, default=0.01)
    ap.add_argument("--lambda_struct", type=float, default=0.05)
    ap.add_argument("--lambda_contact", type=float, default=0.5)
    ap.add_argument("--lock_feature_dim", type=int, default=31, help="If x>lock_dim, remaining dims are treated as ESM-like.")
    ap.add_argument("--lock_feature_scale", type=float, default=1.0, help="Scale for lock physchem features.")
    ap.add_argument("--esm_feature_scale", type=float, default=0.35, help="Down-weight ESM-like features.")
    ap.add_argument("--esm_proj_dim", type=int, default=64, help="Project ESM feature branch to this dimension before fusion.")
    ap.add_argument("--esm_gate_init", type=float, default=0.1, help="Initial gate value for ESM branch contribution.")
    ap.add_argument("--esm_gate_max", type=float, default=0.3, help="Maximum gate value for ESM branch contribution.")
    ap.add_argument("--freeze_esm_epochs", type=int, default=1, help="Freeze ESM projection and gate for first N epochs.")
    ap.add_argument("--rotation_aug", action="store_true", help="Apply random SO(3) rotation to positions to enforce orientation robustness.")
    ap.add_argument("--grad_accum_steps", type=int, default=1)
    ap.add_argument("--warmup_ratio", type=float, default=0.1)
    ap.add_argument("--min_lr_ratio", type=float, default=0.05)
    ap.add_argument("--use_amp", action="store_true")
    ap.add_argument("--max_grad_norm", type=float, default=1.0)
    ap.add_argument("--num_workers", type=int, default=20)
    ap.add_argument("--prefetch_factor", type=int, default=4)
    ap.add_argument("--log_every_steps", type=int, default=20)
    ap.add_argument("--early_stop_patience", type=int, default=40)
    ap.add_argument("--early_stop_min_delta", type=float, default=1e-4)
    ap.add_argument("--early_stop_start_epoch", type=int, default=20)
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--resume_checkpoint", default="", help="Optional checkpoint path; default is <output_dir>/latest.pt")
    ap.add_argument(
        "--resume_lr_floor_ratio",
        type=float,
        default=0.5,
        help="Safe-resume floor multiplier on (args.lr * min_lr_ratio); below this, reset optimizer lr/scheduler.",
    )
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()
    run(args)


if __name__ == "__main__":
    main()
