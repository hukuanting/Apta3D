from pathlib import Path

import pandas as pd
import torch
from torch.utils.data import Dataset
from torch_geometric.data import Data, Batch

from scripts.modeling.config import NUCLEIC_ACID_VOCAB


def _safe_rbf(dist, lower=0.0, upper=20.0, bins=32):
    mu = torch.linspace(lower, upper, bins, device=dist.device)
    sigma = (upper - lower) / bins
    return torch.exp(-((dist.unsqueeze(-1) - mu) / sigma) ** 2)


def _random_rotation_matrix(device):
    a = torch.randn(3, 3, device=device)
    q, _ = torch.linalg.qr(a)
    if torch.det(q) < 0:
        q[:, 0] = -q[:, 0]
    return q


class PretrainV1Dataset(Dataset):
    """
    Dataset for rewritten pretrain_v1.
    Uses versioned contract dataset (metadata.parquet + graphs/*.pt).
    """

    def __init__(self, dataset_root: str, max_seq_len: int = 150, rotation_aug: bool = False):
        self.root = Path(dataset_root)
        self.graph_dir = self.root / "graphs"
        self.meta = pd.read_parquet(self.root / "metadata.parquet")
        self.max_seq_len = max_seq_len
        self.vocab = NUCLEIC_ACID_VOCAB
        self.rotation_aug = rotation_aug

        # Keep only samples with graph artifacts.
        graph_ids = {p.stem for p in self.graph_dir.glob("*.pt")}
        self.meta = self.meta[self.meta["sample_id"].astype(str).isin(graph_ids)].reset_index(drop=True)
        if self.meta.empty:
            raise RuntimeError(f"No matching graph artifacts found under {self.graph_dir}")

    def __len__(self):
        return len(self.meta)

    def _tokenize(self, seq: str):
        ids = [self.vocab["<sos>"]]
        for c in str(seq).upper():
            ids.append(self.vocab.get(c, self.vocab["<unk>"]))
            if len(ids) >= self.max_seq_len - 1:
                break
        ids.append(self.vocab["<eos>"])
        if len(ids) < self.max_seq_len:
            ids += [self.vocab["<pad>"]] * (self.max_seq_len - len(ids))
        return torch.tensor(ids[: self.max_seq_len], dtype=torch.long)

    def __getitem__(self, idx):
        row = self.meta.iloc[idx]
        sid = str(row["sample_id"])
        g = torch.load(self.graph_dir / f"{sid}.pt", weights_only=False)

        x = g["x"].float()
        x_lock = g.get("x_lock", x).float()
        x_esm = g.get("x_esm", torch.zeros((x_lock.size(0), 0), dtype=torch.float32)).float()
        if x_esm.ndim == 1:
            x_esm = x_esm.unsqueeze(-1)
        pos = g.get("pos", torch.zeros((x.size(0), 3), dtype=torch.float32)).float()
        edge_index = g.get("edge_index", None)
        if edge_index is None:
            # Fallback to chain edges.
            if x.size(0) > 1:
                src = torch.arange(0, x.size(0) - 1, dtype=torch.long)
                dst = src + 1
                edge_index = torch.stack([torch.cat([src, dst]), torch.cat([dst, src])], dim=0)
            else:
                edge_index = torch.zeros((2, 0), dtype=torch.long)

        edge_attr = g.get("edge_attr", None)
        if edge_attr is not None:
            edge_attr = edge_attr.float()
            # Guard mismatch by regenerating only when artifact is inconsistent.
            if edge_index.numel() > 0 and edge_attr.size(0) != edge_index.size(1):
                d = (pos[edge_index[0]] - pos[edge_index[1]]).norm(dim=-1)
                edge_attr = _safe_rbf(d, bins=32).float()
        else:
            if edge_index.numel() > 0:
                d = (pos[edge_index[0]] - pos[edge_index[1]]).norm(dim=-1)
                edge_attr = _safe_rbf(d, bins=32).float()
            else:
                edge_attr = torch.zeros((0, 32), dtype=torch.float32)

        dna_seq = row.get("dna_sequence", "")
        tgt = self._tokenize(dna_seq)
        tgt_pad_mask = tgt == self.vocab["<pad>"]

        # v1 global contact competence target: normalized contact density proxy.
        contact_density = float(row.get("contact_density_per_nt", 0.0))
        contact_target = torch.tensor([max(0.0, min(contact_density / 5.0, 1.0))], dtype=torch.float32)

        # Structure supervision optional: use zero placeholder unless graph has dna_backbone_pos.
        dna_pos = torch.zeros((self.max_seq_len, 3), dtype=torch.float32)
        has_struct = torch.tensor(0.0, dtype=torch.float32)
        if "dna_backbone_pos" in g:
            bb = g["dna_backbone_pos"].float()
            n = min(bb.size(0), self.max_seq_len - 2)
            dna_pos[1 : 1 + n] = bb[:n]
            has_struct = torch.tensor(1.0, dtype=torch.float32)

        if self.rotation_aug:
            rot = _random_rotation_matrix(pos.device)
            pos = pos @ rot.T
            if has_struct.item() > 0:
                dna_pos = dna_pos @ rot.T

        return {
            "x": x,
            "x_lock": x_lock,
            "x_esm": x_esm,
            "pos": pos,
            "edge_index": edge_index.long(),
            "edge_attr": edge_attr,
            "dna_tokens": tgt,
            "dna_padding_mask": tgt_pad_mask,
            "dna_pos": dna_pos,
            "has_dna_structure": has_struct,
            "contact_target": contact_target,
            "sample_id": sid,
        }


def collate_pretrain_v1(batch):
    graphs = []
    x_lock = []
    x_esm = []
    dna_tokens = []
    dna_masks = []
    dna_pos = []
    has_struct = []
    contact_targets = []
    sample_ids = []

    for b in batch:
        graphs.append(Data(x=b["x_lock"], pos=b["pos"], edge_index=b["edge_index"], edge_attr=b["edge_attr"]))
        x_lock.append(b["x_lock"])
        x_esm.append(b["x_esm"])
        dna_tokens.append(b["dna_tokens"])
        dna_masks.append(b["dna_padding_mask"])
        dna_pos.append(b["dna_pos"])
        has_struct.append(b["has_dna_structure"])
        contact_targets.append(b["contact_target"])
        sample_ids.append(b["sample_id"])

    bg = Batch.from_data_list(graphs)
    lock_cat = torch.cat(x_lock, dim=0)
    esm_dim = x_esm[0].size(1) if x_esm else 0
    if esm_dim > 0:
        esm_cat = torch.cat(x_esm, dim=0)
    else:
        esm_cat = torch.zeros((lock_cat.size(0), 0), dtype=torch.float32)
    return {
        "x": bg.x,
        "x_lock": lock_cat,
        "x_esm": esm_cat,
        "pos": bg.pos,
        "edge_index": bg.edge_index,
        "edge_attr": bg.edge_attr,
        "batch": bg.batch,
        "dna_tokens": torch.stack(dna_tokens),
        "dna_padding_mask": torch.stack(dna_masks),
        "dna_pos": torch.stack(dna_pos),
        "has_dna_structure": torch.stack(has_struct),
        "contact_target": torch.stack(contact_targets).squeeze(-1),
        "sample_ids": sample_ids,
    }
