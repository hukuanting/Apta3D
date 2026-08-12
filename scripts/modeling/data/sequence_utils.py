"""
sequence_utils.py
=================
DNA sequence encoding, folding feature computation, and augmentation.

All sequence utilities are pure functions with no side effects.
Folding feature computation is deterministic and cached by sequence string
at the dataset level (not here).
"""
from __future__ import annotations
import math
import random
import re
from typing import Dict, List, Tuple

import numpy as np

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

_DNA_BASES = {"A", "C", "G", "T"}
_DNA_COMP: Dict[str, str] = {"A": "T", "T": "A", "C": "G", "G": "C"}
_TOKEN_TABLE: Dict[str, int] = {"A": 1, "C": 2, "G": 3, "T": 4}  # 0=PAD, 5=N/other

_G4_PATTERN = re.compile(r"(?=(G{3,}[ATCG]{1,7}G{3,}[ATCG]{1,7}G{3,}[ATCG]{1,7}G{3,}))")

_DNA_NN_DG37: Dict[str, float] = {
    "AA": -1.00, "TT": -1.00, "AT": -0.88, "TA": -0.58,
    "CA": -1.45, "TG": -1.45, "GT": -1.44, "AC": -1.44,
    "CT": -1.28, "AG": -1.28, "GA": -1.30, "TC": -1.30,
    "CG": -2.17, "GC": -2.24, "GG": -1.84, "CC": -1.84,
}


# ---------------------------------------------------------------------------
# Tokenization
# ---------------------------------------------------------------------------

def encode_dna_sequence(seq: str) -> List[int]:
    """Encode a DNA sequence to token ids.

    Token map: PAD=0, A=1, C=2, G=3, T=4, N/other=5.
    Input string is upper-cased; non-ACGT characters become token 5.
    Empty string returns [].
    """
    return [_TOKEN_TABLE.get(ch, 5) for ch in str(seq or "").upper()]


# ---------------------------------------------------------------------------
# Folding Features
# ---------------------------------------------------------------------------

def _max_run(s: str, allowed: set) -> int:
    best = cur = 0
    for ch in s:
        cur = (cur + 1) if ch in allowed else 0
        best = max(best, cur)
    return best


def _reverse_complement(seq: str) -> str:
    return "".join(_DNA_COMP.get(ch, "N") for ch in reversed(seq))


def _nn_energy_proxy(seq: str) -> float:
    vals = [_DNA_NN_DG37[seq[i:i+2]] for i in range(len(seq)-1) if seq[i:i+2] in _DNA_NN_DG37]
    return float(sum(vals) / len(vals)) if vals else 0.0


def _dinuc_entropy(seq: str) -> float:
    counts: Dict[str, int] = {}
    total = 0
    for i in range(len(seq) - 1):
        d = seq[i:i+2]
        if d[0] in _DNA_BASES and d[1] in _DNA_BASES:
            counts[d] = counts.get(d, 0) + 1
            total += 1
    if total == 0:
        return 0.0
    ent = -sum((c/total) * math.log(max(1e-9, c/total)) for c in counts.values())
    return float(ent / math.log(16.0))


def _hairpin_proxy(seq: str, min_stem: int = 3, max_stem: int = 8,
                   min_loop: int = 3, max_loop: int = 12) -> Tuple[int, int]:
    n = len(seq)
    if n < (2 * min_stem + min_loop):
        return 0, 0
    best_stem = hit_count = 0
    stem_upper = min(max_stem, max(0, (n - min_loop) // 2))
    for stem in range(min_stem, stem_upper + 1):
        for i in range(0, n - (2 * stem + min_loop) + 1):
            loop_max_local = min(max_loop, n - (i + 2 * stem))
            for loop in range(min_loop, loop_max_local + 1):
                j = i + stem + loop
                left = seq[i:i+stem]
                right = seq[j:j+stem]
                if len(left) < stem or len(right) < stem:
                    continue
                m = sum(1 for a, b in zip(left, reversed(right)) if _DNA_COMP.get(a, "N") == b)
                if m >= stem - 1:
                    hit_count += 1
                    best_stem = max(best_stem, m)
    return best_stem, hit_count


def _self_complementarity_local(seq: str) -> Tuple[float, float]:
    """Smith-Waterman alignment of sequence against its reverse complement."""
    rc = _reverse_complement(seq)
    n, m = len(seq), len(rc)
    if n == 0 or m == 0:
        return 0.0, 0.0
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    best = 0
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            score = 2 if seq[i-1] == rc[j-1] else -1
            v = max(0, dp[i-1][j-1]+score, dp[i-1][j]-1, dp[i][j-1]-1)
            dp[i][j] = v
            best = max(best, v)
    max_theory = max(1.0, 2.0 * min(n, m))
    return float(best / max_theory), float(min(1.0, best / max(1.0, n)))


def compute_folding_features(seq: str) -> List[float]:
    """Compute 20 handcrafted DNA folding / composition features.

    Input: DNA sequence string (any case; non-ACGT ignored).
    Returns: List[float] of length FOLD_FEATURE_DIM.
    Empty/invalid input returns a zero vector.
    """
    s = "".join(ch for ch in (seq or "").upper() if ch in _DNA_BASES)
    n = len(s)
    if n == 0:
        return [0.0] * FOLD_FEATURE_DIM
    g = s.count("G"); c = s.count("C"); a = s.count("A"); t = s.count("T")
    gc = (g + c) / n
    at = (a + t) / n
    purine = (a + g) / n
    pyrimidine = (c + t) / n
    max_g = _max_run(s, {"G"})
    max_gc = _max_run(s, {"G", "C"})
    max_at = _max_run(s, {"A", "T"})
    max_poly = max(_max_run(s, {b}) for b in "ACGT")
    g4_count = len(_G4_PATTERN.findall(s))
    best_stem, hairpin_count = _hairpin_proxy(s)
    self_comp, self_cover = _self_complementarity_local(s)
    nn_dg = _nn_energy_proxy(s)
    dimer_ent = _dinuc_entropy(s)
    paired_proxy = min(1.0, (2.0 * best_stem) / max(1, n))
    g4_density = min(1.0, g4_count / max(1.0, n / 20.0))
    nn_dg_norm = min(1.0, max(0.0, (-nn_dg - 0.5) / 1.8))
    return [
        min(1.0, n / 120.0),       # length_norm
        gc,                         # gc_fraction
        g / n,                      # g_fraction
        c / n,                      # c_fraction
        at,                         # at_fraction
        purine,
        pyrimidine,
        min(1.0, max_g / 8.0),
        min(1.0, max_gc / 12.0),
        min(1.0, max_at / 12.0),
        min(1.0, max_poly / 12.0),
        min(1.0, g4_count / 4.0),
        g4_density,
        min(1.0, best_stem / 8.0),
        min(1.0, hairpin_count / 10.0),
        paired_proxy,
        self_comp,
        self_cover,
        nn_dg_norm,
        dimer_ent,
    ]


# Expose the feature dimensionality as a module constant.
FOLD_FEATURE_DIM: int = len(compute_folding_features("ACGT"))  # = 20


# ---------------------------------------------------------------------------
# Augmentation
# ---------------------------------------------------------------------------

def augment_dna_sequence(
    seq: str,
    p_sub: float = 0.05,
    p_rc: float = 0.3,
    p_shuffle_window: float = 0.1,
    protect_nt_supervision: bool = False,
) -> str:
    """Apply stochastic DNA sequence augmentation.

    Args:
        seq: Input DNA sequence.
        p_sub: Per-base substitution probability.
        p_rc: Probability of reverse-complementing the full sequence.
              Set to 0 when NT supervision is active (RC breaks positional alignment).
        p_shuffle_window: Probability of local-window shuffling.
              Set to 0 when NT supervision is active.
        protect_nt_supervision: If True, disables RC and shuffle to preserve
              nucleotide-level positional alignment with supervision targets.
    """
    if protect_nt_supervision:
        p_rc = 0.0
        p_shuffle_window = 0.0
    bases = list("ACGT")
    seq_list = list(str(seq or "").upper())
    for i in range(len(seq_list)):
        if seq_list[i] in _DNA_BASES and random.random() < p_sub:
            seq_list[i] = random.choice([b for b in bases if b != seq_list[i]])
    out = "".join(seq_list)
    if random.random() < p_rc:
        out = _reverse_complement(out)
    if random.random() < p_shuffle_window and len(out) >= 6:
        win = random.randint(3, min(6, len(out) // 2))
        start = random.randint(0, len(out) - win)
        region = list(out[start:start+win])
        random.shuffle(region)
        out = out[:start] + "".join(region) + out[start+win:]
    return out


# ---------------------------------------------------------------------------
# NT supervision normalization
# ---------------------------------------------------------------------------

def normalize_nt_supervision_array(values, length: int) -> np.ndarray:
    """Normalize a per-nucleotide supervision array to a fixed target length.

    Pads with zeros if values is shorter than length; truncates if longer.
    Returns float32 array of shape (length,).
    """
    arr = np.asarray(values if values is not None else [], dtype=np.float32).reshape(-1)
    tgt_len = int(max(0, length))
    if tgt_len <= 0:
        return np.zeros((0,), dtype=np.float32)
    if arr.size == tgt_len:
        return arr.astype(np.float32, copy=False)
    out = np.zeros((tgt_len,), dtype=np.float32)
    if arr.size > 0:
        n = min(tgt_len, arr.size)
        out[:n] = arr[:n]
    return out
