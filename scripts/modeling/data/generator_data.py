from __future__ import annotations

import random
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
import torch
from torch.utils.data import Dataset


GENERATOR_VOCAB = {
    "<pad>": 0,
    "A": 1,
    "C": 2,
    "G": 3,
    "T": 4,
    "N": 5,
    "<bos>": 6,
    "<eos>": 7,
}
GENERATOR_ID_TO_TOKEN = {v: k for k, v in GENERATOR_VOCAB.items()}


# ---------------------------------------------------------------------------
# W5: Length bin helper
# ---------------------------------------------------------------------------

def seq_len_to_bin(seq_len: int, bin_size: int = 5, min_len: int = 15, n_bins: int = 14) -> int:
    """Map a sequence length to a length-conditioning bin index [0, n_bins].

    Bin 0 = unconditional / unknown (used when length is not available).
    Bins 1..n_bins correspond to [min_len, min_len+bin_size), etc.
    """
    if seq_len <= 0:
        return 0
    idx = max(0, (seq_len - min_len) // bin_size) + 1
    return min(idx, n_bins)


def clean_dna_sequence(seq: str) -> str:
    seq = str(seq or "").strip().upper().replace("U", "T")
    return "".join(ch if ch in {"A", "C", "G", "T"} else "N" for ch in seq)


def reverse_complement(seq: str) -> str:
    table = str.maketrans({"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"})
    return clean_dna_sequence(seq).translate(table)[::-1]


def apply_primer_trimming_hook(
    seq: str,
    sequence_view: str = "full",
    primer_trim_left: int = 0,
    primer_trim_right: int = 0,
) -> str:
    seq = clean_dna_sequence(seq)
    if str(sequence_view).strip().lower() == "full":
        return seq
    left = max(0, int(primer_trim_left))
    right = max(0, int(primer_trim_right))
    if left == 0 and right == 0:
        return seq
    end = len(seq) - right if right > 0 else len(seq)
    if left >= end:
        return ""
    return clean_dna_sequence(seq[left:end])


def encode_generator_sequence(seq: str, add_bos: bool = True, add_eos: bool = True) -> list[int]:
    seq = clean_dna_sequence(seq)
    toks: list[int] = []
    if add_bos:
        toks.append(GENERATOR_VOCAB["<bos>"])
    toks.extend(GENERATOR_VOCAB.get(ch, GENERATOR_VOCAB["N"]) for ch in seq)
    if add_eos:
        toks.append(GENERATOR_VOCAB["<eos>"])
    return toks


def decode_generator_tokens(tokens: list[int] | torch.Tensor) -> str:
    if isinstance(tokens, torch.Tensor):
        toks = tokens.detach().cpu().tolist()
    else:
        toks = list(tokens)
    out = []
    for tid in toks:
        if tid == GENERATOR_VOCAB["<eos>"]:
            break
        tok = GENERATOR_ID_TO_TOKEN.get(int(tid), "")
        if tok in {"A", "C", "G", "T", "N"}:
            out.append(tok)
    return "".join(out)


def _shift_autoregressive(tokens: list[int]) -> tuple[list[int], list[int]]:
    return tokens[:-1], tokens[1:]


def _pad_token_batch(token_lists: list[list[int]]) -> torch.Tensor:
    max_len = max((len(x) for x in token_lists), default=1)
    out = torch.full((len(token_lists), max_len), GENERATOR_VOCAB["<pad>"], dtype=torch.long)
    for i, toks in enumerate(token_lists):
        if toks:
            out[i, : len(toks)] = torch.tensor(toks, dtype=torch.long)
    return out


def _read_csv_with_fallback(path: Path) -> pd.DataFrame:
    encodings = ("utf-8", "utf-8-sig", "latin1", "cp950")
    last_err: Exception | None = None
    for enc in encodings:
        try:
            return pd.read_csv(path, encoding=enc)
        except Exception as exc:
            last_err = exc
    raise RuntimeError(f"Failed to read CSV {path} with fallback encodings.") from last_err


def _detect_sequence_column(columns: list[str]) -> Optional[str]:
    preferred = ["Sequence", "sequence", "Aptamer Sequence"]
    for col in preferred:
        if col in columns:
            return col
    lowered = {str(c).strip().lower(): c for c in columns}
    for key, original in lowered.items():
        if "sequence" in key and "template" not in key:
            return str(original)
    return None


def _load_raw_sequence_csvs(csv_paths: list[str] | None) -> list[str]:
    seqs: list[str] = []
    for raw_path in csv_paths or []:
        path = Path(str(raw_path))
        if not path.exists() or path.suffix.lower() != ".csv":
            continue
        df = _read_csv_with_fallback(path)
        seq_col = _detect_sequence_column(list(df.columns))
        if not seq_col:
            continue
        seqs.extend(df[seq_col].astype(str).tolist())
    return seqs


class DNALanguageModelDataset(Dataset):
    def __init__(
        self,
        pretrain_metadata_path: str | Path,
        finetune_metadata_path: str | Path,
        raw_sequence_csv_paths: list[str] | None = None,
        min_seq_len: int = 6,
        max_seq_len: int = 140,
        max_sequences: int = 0,
        sequence_view: str = "full",
        primer_trim_left: int = 0,
        primer_trim_right: int = 0,
        reverse_complement_prob: float = 0.0,
        substitution_prob: float = 0.0,
        random_crop_prob: float = 0.0,
        seed: int = 42,
    ):
        seqs: list[str] = []
        for path_str, col in [
            (pretrain_metadata_path, "dna_sequence"),
            (finetune_metadata_path, "aptamer_sequence_model"),
        ]:
            path = Path(path_str)
            if not path.exists():
                continue
            df = pd.read_parquet(path)
            if col not in df.columns:
                continue
            seqs.extend(df[col].astype(str).tolist())
        seqs.extend(_load_raw_sequence_csvs(raw_sequence_csv_paths))
        uniq = []
        seen = set()
        for seq in seqs:
            seq = apply_primer_trimming_hook(seq, sequence_view, primer_trim_left, primer_trim_right)
            if min_seq_len <= len(seq) <= max_seq_len and seq and seq not in seen:
                seen.add(seq)
                uniq.append(seq)
        if max_sequences > 0 and len(uniq) > max_sequences:
            rng = random.Random(seed)
            rng.shuffle(uniq)
            uniq = uniq[:max_sequences]
        self.sequences = uniq
        self.min_seq_len = int(min_seq_len)
        self.max_seq_len = int(max_seq_len)
        self.rc_prob = float(reverse_complement_prob)
        self.sub_prob = float(substitution_prob)
        self.crop_prob = float(random_crop_prob)
        self.rng = random.Random(seed)

    def __len__(self) -> int:
        return len(self.sequences)

    def _augment(self, seq: str) -> str:
        seq = clean_dna_sequence(seq)
        if self.rc_prob > 0 and self.rng.random() < self.rc_prob:
            seq = reverse_complement(seq)
        if self.crop_prob > 0 and len(seq) > self.min_seq_len and self.rng.random() < self.crop_prob:
            keep_len = self.rng.randint(max(self.min_seq_len, len(seq) // 2), len(seq))
            start = self.rng.randint(0, max(0, len(seq) - keep_len))
            seq = seq[start : start + keep_len]
        if self.sub_prob > 0:
            bases = ["A", "C", "G", "T"]
            chars = list(seq)
            for i, ch in enumerate(chars):
                if ch in bases and self.rng.random() < self.sub_prob:
                    chars[i] = self.rng.choice([b for b in bases if b != ch])
            seq = "".join(chars)
        return seq

    def __getitem__(self, idx: int) -> dict:
        seq = self._augment(self.sequences[idx])
        toks = encode_generator_sequence(seq, add_bos=True, add_eos=True)
        inp, tgt = _shift_autoregressive(toks)
        return {"sequence": seq, "input_tokens": inp, "target_tokens": tgt}


class ConditionalGeneratorDataset(Dataset):
    def __init__(
        self,
        metadata_path: pd.DataFrame | str | Path,
        sequence_view: str = "full",
        primer_trim_left: int = 0,
        primer_trim_right: int = 0,
        reverse_complement_prob: float = 0.0,
        substitution_prob: float = 0.0,
        random_crop_prob: float = 0.0,
        kd_weight_power: float = 0.0,
        seed: int = 42,
    ):
        if isinstance(metadata_path, pd.DataFrame):
            df = metadata_path.copy()
        else:
            df = pd.read_parquet(metadata_path).copy()
        df = df[df["graph_path"].astype(str).ne("")].copy()
        df = df[df["aptamer_sequence_model"].astype(str).ne("")].copy()
        self.df = df.reset_index(drop=True)
        self.sequence_view = str(sequence_view).strip().lower()
        self.primer_trim_left = int(primer_trim_left)
        self.primer_trim_right = int(primer_trim_right)
        self.rc_prob = float(reverse_complement_prob)
        self.sub_prob = float(substitution_prob)
        self.crop_prob = float(random_crop_prob)
        self.kd_weight_power = float(kd_weight_power)
        self.rng = random.Random(seed)

    def __len__(self) -> int:
        return len(self.df)

    def _augment(self, seq: str) -> str:
        seq = apply_primer_trimming_hook(seq, self.sequence_view, self.primer_trim_left, self.primer_trim_right)
        if self.rc_prob > 0 and self.rng.random() < self.rc_prob:
            seq = reverse_complement(seq)
        # Under the v1 full-sequence contract, crop would change the supervision target.
        if self.sequence_view != "full" and self.crop_prob > 0 and len(seq) > 12 and self.rng.random() < self.crop_prob:
            keep_len = self.rng.randint(max(6, len(seq) // 2), len(seq))
            start = self.rng.randint(0, max(0, len(seq) - keep_len))
            seq = seq[start : start + keep_len]
        if self.sub_prob > 0:
            bases = ["A", "C", "G", "T"]
            chars = list(seq)
            for i, ch in enumerate(chars):
                if ch in bases and self.rng.random() < self.sub_prob:
                    chars[i] = self.rng.choice([b for b in bases if b != ch])
            seq = "".join(chars)
        return seq

    def __getitem__(self, idx: int) -> dict:
        row = self.df.iloc[idx]
        graph = torch.load(str(row["graph_path"]), map_location="cpu", weights_only=True)
        seq = self._augment(str(row["aptamer_sequence_model"]))
        toks = encode_generator_sequence(seq, add_bos=True, add_eos=True)
        inp, tgt = _shift_autoregressive(toks)
        sample_weight = 1.0
        kd = row.get("kd_nm", None)
        if kd is not None and str(kd) != "nan":
            try:
                kd_val = max(float(kd), 1e-6)
                sample_weight = float(1.0 / (1.0 + kd_val)) ** self.kd_weight_power
            except Exception:
                sample_weight = 1.0
        try:
            sample_weight *= float(row.get("source_weight", 1.0))
        except Exception:
            pass
        # W5: compute length bin for conditioning
        length_bin = seq_len_to_bin(len(seq))
        return {
            "record_id": str(row.get("record_id", "")),
            "sample_id": str(row.get("sample_id", "")),
            "parent_record_id": str(row.get("parent_record_id", "")),
            "source": str(row.get("source", "")),
            "pure_protein_id": str(row.get("pure_protein_id", "")),
            "dna_chain_id": str(row.get("dna_chain_id", "")),
            "site_id": str(row.get("site_id", "")),
            "aptamer_sequence_model": str(row.get("aptamer_sequence_model", "")),
            "sequence": seq,
            "graph": graph,
            "input_tokens": inp,
            "target_tokens": tgt,
            "sample_weight": sample_weight,
            "length_bin": length_bin,
        }


class DPOPreferenceDataset(Dataset):
    def __init__(self, preference_rows: pd.DataFrame | str | Path):
        if isinstance(preference_rows, (str, Path)):
            df = pd.read_parquet(preference_rows)
        else:
            df = preference_rows.copy()
        self.df = df.reset_index(drop=True)
        # W1: detect if this is multi-token (2D) or single-vector (1D) format
        self._multi_token = "site_emb_shape" in self.df.columns

    def __len__(self) -> int:
        return len(self.df)

    @staticmethod
    def _to_python_nested(value):
        if isinstance(value, np.ndarray):
            if value.ndim == 0:
                return DPOPreferenceDataset._to_python_nested(value.item())
            return [DPOPreferenceDataset._to_python_nested(v) for v in value.tolist()]
        if isinstance(value, (list, tuple)):
            return [DPOPreferenceDataset._to_python_nested(v) for v in value]
        return value

    @staticmethod
    def _coerce_numeric_array(value, dtype=np.float32) -> np.ndarray:
        try:
            return np.asarray(value, dtype=dtype)
        except (TypeError, ValueError):
            nested = DPOPreferenceDataset._to_python_nested(value)
            return np.asarray(nested, dtype=dtype)

    def __getitem__(self, idx: int) -> dict:
        row = self.df.iloc[idx]
        if self._multi_token:
            # W1: reconstruct [N, H] tensor from flat list + shape
            shape = list(row["site_emb_shape"])            # [N_max, H]
            site_emb_np = self._coerce_numeric_array(row["site_emb"], dtype=np.float32).reshape(shape)
            site_emb = torch.from_numpy(site_emb_np)
            mask_raw = row.get("site_mask", [])
            if len(mask_raw) == shape[0]:
                site_mask = torch.tensor(mask_raw, dtype=torch.bool)
            else:
                site_mask = torch.ones(shape[0], dtype=torch.bool)
        else:
            # Legacy: single vector [H]
            site_emb = torch.from_numpy(self._coerce_numeric_array(row["site_emb"], dtype=np.float32))
            site_mask = None

        winner = encode_generator_sequence(str(row["winner_seq"]), add_bos=True, add_eos=True)
        loser = encode_generator_sequence(str(row["loser_seq"]), add_bos=True, add_eos=True)
        w_inp, w_tgt = _shift_autoregressive(winner)
        l_inp, l_tgt = _shift_autoregressive(loser)
        winner_reward = float(row.get("winner_reward", 1.0))
        loser_reward = float(row.get("loser_reward", 0.0))
        return {
            "site_emb": site_emb,
            "site_mask": site_mask,          # W1: may be None for legacy
            "winner_input_tokens": w_inp,
            "winner_target_tokens": w_tgt,
            "loser_input_tokens": l_inp,
            "loser_target_tokens": l_tgt,
            "winner_reward": winner_reward,
            "loser_reward": loser_reward,
        }


def collate_generator_lm(batch_items: list[dict]) -> dict:
    return {
        "input_tokens": _pad_token_batch([b["input_tokens"] for b in batch_items]),
        "target_tokens": _pad_token_batch([b["target_tokens"] for b in batch_items]),
        "sequence": [b["sequence"] for b in batch_items],
    }


def collate_generator_conditional(batch_items: list[dict]) -> dict:
    from .collators import _build_protein_batch

    return {
        "graph": _build_protein_batch([b["graph"] for b in batch_items]),
        "graphs": [b["graph"] for b in batch_items],
        "input_tokens": _pad_token_batch([b["input_tokens"] for b in batch_items]),
        "target_tokens": _pad_token_batch([b["target_tokens"] for b in batch_items]),
        "sample_weight": torch.tensor([b["sample_weight"] for b in batch_items], dtype=torch.float32),
        # W5: length conditioning bins
        "length_bin": torch.tensor([b["length_bin"] for b in batch_items], dtype=torch.long),
        "record_id": [b["record_id"] for b in batch_items],
        "sample_id": [b["sample_id"] for b in batch_items],
        "parent_record_id": [b.get("parent_record_id", "") for b in batch_items],
        "source": [b["source"] for b in batch_items],
        "pure_protein_id": [b.get("pure_protein_id", "") for b in batch_items],
        "dna_chain_id": [b.get("dna_chain_id", "") for b in batch_items],
        "site_id": [b.get("site_id", "") for b in batch_items],
        "aptamer_sequence_model": [b.get("aptamer_sequence_model", "") for b in batch_items],
        "sequence": [b["sequence"] for b in batch_items],
    }


def collate_generator_dpo(batch_items: list[dict]) -> dict:
    # W1: handle both single-vector [H] and multi-token [N, H] site_emb
    emb_list = [b["site_emb"] for b in batch_items]
    mask_list = [b.get("site_mask") for b in batch_items]

    if emb_list[0].ndim == 2:
        # Multi-token: pad N dimension to max across batch
        max_n = max(e.size(0) for e in emb_list)
        H = emb_list[0].size(1)
        padded_emb = torch.zeros(len(emb_list), max_n, H, dtype=torch.float32)
        padded_mask = torch.zeros(len(emb_list), max_n, dtype=torch.bool)
        for i, (e, m) in enumerate(zip(emb_list, mask_list)):
            n = e.size(0)
            padded_emb[i, :n] = e
            if m is not None and m.shape[0] == n:
                padded_mask[i, :n] = m
            else:
                padded_mask[i, :n] = True  # assume all valid if mask missing
        site_emb_batch = padded_emb
        site_mask_batch = padded_mask
    else:
        # Legacy single-vector: [B, H]
        site_emb_batch = torch.stack(emb_list, dim=0)
        site_mask_batch = None

    return {
        "site_emb": site_emb_batch,
        "site_mask": site_mask_batch,                          # W1: [B, N] or None
        "winner_input_tokens": _pad_token_batch([b["winner_input_tokens"] for b in batch_items]),
        "winner_target_tokens": _pad_token_batch([b["winner_target_tokens"] for b in batch_items]),
        "loser_input_tokens": _pad_token_batch([b["loser_input_tokens"] for b in batch_items]),
        "loser_target_tokens": _pad_token_batch([b["loser_target_tokens"] for b in batch_items]),
        # reward_margin used for soft labels: abs gap, clamped ≥ 0
        "reward_margin": torch.tensor(
            [abs(b["winner_reward"] - b["loser_reward"]) for b in batch_items],
            dtype=torch.float32,
        ),
    }
