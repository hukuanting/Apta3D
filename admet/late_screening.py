from __future__ import annotations

import argparse
import json
import math
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.Polypeptide import is_aa


DNA_BASES = {"A", "T", "C", "G"}
DNA_COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
DNA_RESIDUES = {
    "DA",
    "DC",
    "DG",
    "DT",
    "DA5",
    "DC5",
    "DG5",
    "DT5",
    "DA3",
    "DC3",
    "DG3",
    "DT3",
    "A",
    "C",
    "G",
    "T",
    "U",
}


@dataclass
class ClinicalProfile:
    name: str = "custom"
    use_case: str = "therapeutic"
    administration_route: str = "iv"
    target_location: str = "blood"
    exposure_goal: str = "sustained"
    target_type: str = "protein"
    need_internalization: bool = False
    biofluid: str = "serum"
    serum_percent: float = 100.0
    ionic_strength_mM: float = 150.0
    magnesium_mM: float = 1.0
    potassium_mM: float = 5.0
    ph: float = 7.4
    temperature_c: float = 37.0
    species: str = "human"
    formulation: str = "naked"
    selected_modifications: List[str] = field(default_factory=list)
    dose_nM: float = 10.0
    safety_tolerance: str = "standard"
    preferred_length_min: int = 20
    preferred_length_max: int = 60
    allow_g4: bool = True
    max_cpg: int = 2


PRESET_PROFILES: Dict[str, ClinicalProfile] = {
    "iv_systemic": ClinicalProfile(
        name="iv_systemic",
        administration_route="iv",
        target_location="blood",
        exposure_goal="sustained",
        biofluid="serum",
        selected_modifications=["2'-O-methyl", "PEGylation"],
        preferred_length_min=25,
        preferred_length_max=55,
        max_cpg=1,
    ),
    "local_tumor": ClinicalProfile(
        name="local_tumor",
        administration_route="intratumoral",
        target_location="tumor_local",
        exposure_goal="local_short",
        biofluid="interstitial",
        serum_percent=10.0,
        selected_modifications=["2'-O-methyl"],
        dose_nM=100.0,
        preferred_length_min=20,
        preferred_length_max=70,
        max_cpg=2,
    ),
    "cell_internalization": ClinicalProfile(
        name="cell_internalization",
        administration_route="iv",
        target_location="cell_surface_then_internalized",
        exposure_goal="sustained",
        target_type="cell_surface_receptor",
        need_internalization=True,
        formulation="nanoparticle",
        selected_modifications=["2'-fluoro", "2'-O-methyl"],
        dose_nM=50.0,
        preferred_length_min=20,
        preferred_length_max=45,
        max_cpg=1,
    ),
    "in_vitro_diagnostic": ClinicalProfile(
        name="in_vitro_diagnostic",
        use_case="diagnostic",
        administration_route="in_vitro",
        target_location="assay",
        exposure_goal="short",
        biofluid="buffer",
        serum_percent=0.0,
        formulation="surface_immobilized",
        dose_nM=1.0,
        preferred_length_min=15,
        preferred_length_max=60,
        max_cpg=4,
    ),
}


def sanitize_sequence(seq: str) -> str:
    seq = str(seq or "").upper().replace("U", "T")
    return "".join(base for base in seq if base in DNA_BASES)


def calculate_gc(seq: str) -> float:
    return 0.0 if not seq else (seq.count("G") + seq.count("C")) / len(seq)


def count_cpg(seq: str) -> int:
    return sum(1 for i in range(len(seq) - 1) if seq[i : i + 2] == "CG")


def find_homopolymers(seq: str, threshold: int = 5) -> List[str]:
    if not seq:
        return []
    runs: List[str] = []
    current = seq[0]
    current_len = 1
    for ch in seq[1:]:
        if ch == current:
            current_len += 1
        else:
            if current_len >= threshold:
                runs.append(f"{current}{current_len}")
            current = ch
            current_len = 1
    if current_len >= threshold:
        runs.append(f"{current}{current_len}")
    return runs


def analyze_complexity(seq: str, k: int = 3) -> float:
    if not seq:
        return 0.0
    if len(seq) < k:
        return 1.0
    kmers = {seq[i : i + k] for i in range(len(seq) - k + 1)}
    return len(kmers) / (len(seq) - k + 1)


def shannon_entropy(seq: str) -> float:
    if not seq:
        return 0.0
    probs = [seq.count(base) / len(seq) for base in DNA_BASES if seq.count(base)]
    return -sum(p * math.log2(p) for p in probs)


def reverse_complement(seq: str) -> str:
    return "".join(DNA_COMPLEMENT.get(ch, "N") for ch in reversed(seq))


def longest_self_complementary_stretch(seq: str, min_k: int = 4) -> int:
    rc = reverse_complement(seq)
    for k in range(len(seq), min_k - 1, -1):
        kmers = {seq[i : i + k] for i in range(len(seq) - k + 1)}
        rc_kmers = {rc[i : i + k] for i in range(len(rc) - k + 1)}
        if kmers & rc_kmers:
            return k
    return 0


def self_dimer_risk_score(seq: str) -> float:
    stretch = longest_self_complementary_stretch(seq)
    gc = calculate_gc(seq)
    return min(1.0, (stretch / max(len(seq), 1)) * 0.7 + gc * 0.3)


def nussinov(sequence: str) -> Tuple[int, str]:
    n = len(sequence)
    if n == 0:
        return 0, ""
    dp = np.zeros((n, n), dtype=int)
    for gap in range(1, n):
        for i in range(n - gap):
            j = i + gap
            scores = [dp[i, j - 1]]
            if DNA_COMPLEMENT.get(sequence[i]) == sequence[j]:
                scores.append(dp[i + 1, j - 1] + 1)
            else:
                scores.append(dp[i + 1, j - 1])
            for split in range(i + 1, j):
                scores.append(dp[i, split] + dp[split + 1, j])
            dp[i, j] = max(scores)
    structure = ["."] * n

    def backtrack(i: int, j: int) -> None:
        if i >= j:
            return
        if dp[i, j] == dp[i, j - 1]:
            backtrack(i, j - 1)
            return
        if DNA_COMPLEMENT.get(sequence[i]) == sequence[j] and dp[i, j] == dp[i + 1, j - 1] + 1:
            structure[i] = "("
            structure[j] = ")"
            backtrack(i + 1, j - 1)
            return
        for split in range(i + 1, j):
            if dp[i, j] == dp[i, split] + dp[split + 1, j]:
                backtrack(i, split)
                backtrack(split + 1, j)
                return

    backtrack(0, n - 1)
    return int(dp[0, n - 1]), "".join(structure)


def end_protection_score(structure: str, window: int = 3) -> float:
    if not structure or len(structure) < window * 2:
        return 0.0
    left = sum(1 for ch in structure[:window] if ch != ".")
    right = sum(1 for ch in structure[-window:] if ch != ".")
    return (left + right) / (window * 2)


def has_g4_motif(seq: str) -> bool:
    import re

    pattern_g3 = r"G{3,}.{1,7}G{3,}.{1,7}G{3,}.{1,7}G{3,}"
    pattern_g2 = r"G{2,}.{1,7}G{2,}.{1,7}G{2,}.{1,7}G{2,}"
    return bool(re.search(pattern_g3, seq)) or bool(re.search(pattern_g2, seq))


def delta_g_proxy(seq: str, nuss_pairs: int, has_g4: bool) -> float:
    gc = calculate_gc(seq)
    return round(-0.55 * nuss_pairs - 3.0 * gc - (3.5 if has_g4 else 0.0), 3)


def normalize_series(series: pd.Series, higher_is_better: bool = True) -> pd.Series:
    values = pd.to_numeric(series, errors="coerce").astype(float)
    valid = values.dropna()
    if valid.empty:
        return pd.Series(np.full(len(series), np.nan), index=series.index)
    lo = valid.min()
    hi = valid.max()
    if math.isclose(lo, hi):
        base = pd.Series(np.ones(len(series)), index=series.index)
    else:
        base = (values - lo) / (hi - lo)
    return base if higher_is_better else 1.0 - base


def weighted_sum(df: pd.DataFrame, terms: Sequence[Tuple[str, float]]) -> pd.Series:
    total_weight = sum(weight for _, weight in terms)
    out = pd.Series(np.zeros(len(df)), index=df.index, dtype=float)
    for col, weight in terms:
        out += pd.to_numeric(df[col], errors="coerce").fillna(0.0) * weight
    return out / max(total_weight, 1e-8)


def fold_metrics(seq: str) -> Dict[str, object]:
    pairs, structure = nussinov(seq)
    folding_ratio = 0.0 if not seq else (2 * pairs) / len(seq)
    g4 = has_g4_motif(seq)
    return {
        "nussinov_pairs": pairs,
        "folding_ratio": round(folding_ratio, 4),
        "structure": structure,
        "end_protection_score": round(end_protection_score(structure), 4),
        "has_g4": g4,
    }


def compute_stage1_metrics(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out["sequence"] = out["sequence"].apply(sanitize_sequence)
    out["length"] = out["sequence"].str.len()
    out["gc_content"] = out["sequence"].apply(calculate_gc)
    out["cpg_count"] = out["sequence"].apply(count_cpg)
    out["complexity_score"] = out["sequence"].apply(analyze_complexity)
    out["shannon_entropy"] = out["sequence"].apply(shannon_entropy)
    out["homopolymers"] = out["sequence"].apply(lambda seq: ";".join(find_homopolymers(seq)) or "None")
    out["max_self_complement_stretch"] = out["sequence"].apply(longest_self_complementary_stretch)
    out["self_dimer_risk"] = out["sequence"].apply(self_dimer_risk_score)
    fold_df = out["sequence"].apply(lambda seq: pd.Series(fold_metrics(seq)))
    out = pd.concat([out, fold_df], axis=1)
    out["delta_g_proxy"] = out.apply(
        lambda row: delta_g_proxy(str(row["sequence"]), int(row["nussinov_pairs"]), bool(row["has_g4"])),
        axis=1,
    )
    out["basic_pass"] = (
        out["length"].between(15, 120)
        & out["gc_content"].between(0.30, 0.75)
        & (out["homopolymers"] == "None")
        & (out["complexity_score"] >= 0.45)
    )
    scored = pd.DataFrame(index=out.index)
    scored["gc_norm"] = 1.0 - (out["gc_content"] - 0.5).abs() / 0.5
    scored["complexity_norm"] = normalize_series(out["complexity_score"], True)
    scored["entropy_norm"] = normalize_series(out["shannon_entropy"], True)
    scored["fold_norm"] = normalize_series(out["folding_ratio"], True)
    scored["dg_norm"] = normalize_series(out["delta_g_proxy"], False)
    scored["end_norm"] = normalize_series(out["end_protection_score"], True)
    scored["self_dimer_norm"] = normalize_series(out["self_dimer_risk"], False)
    scored["cpg_norm"] = normalize_series(out["cpg_count"], False)
    scored["homopolymer_norm"] = (out["homopolymers"] == "None").astype(float)
    out["sequence_score"] = weighted_sum(
        scored,
        [
            ("gc_norm", 1.1),
            ("complexity_norm", 1.0),
            ("entropy_norm", 0.8),
            ("fold_norm", 1.2),
            ("dg_norm", 1.1),
            ("end_norm", 0.8),
            ("self_dimer_norm", 1.0),
            ("cpg_norm", 0.8),
            ("homopolymer_norm", 0.7),
        ],
    ).round(4)
    return out


def parse_structure_file(path: Path):
    parser = MMCIFParser(QUIET=True) if path.suffix.lower() == ".cif" else PDBParser(QUIET=True)
    return parser.get_structure(path.stem, str(path))


def chain_is_protein(chain) -> bool:
    residues = list(chain)
    if not residues:
        return False
    aa_count = sum(1 for residue in residues if is_aa(residue, standard=True))
    return aa_count / len(residues) > 0.8


def collect_atoms_by_type(structure):
    protein_coords: List[np.ndarray] = []
    protein_elements: List[str] = []
    dna_coords: List[np.ndarray] = []
    dna_elements: List[str] = []
    model = structure[0]
    for chain in model:
        is_protein_chain = chain_is_protein(chain)
        for residue in chain:
            if is_protein_chain:
                for atom in residue:
                    protein_coords.append(atom.coord)
                    protein_elements.append((atom.element or atom.name[0]).strip().upper())
            elif residue.resname.strip() in DNA_RESIDUES:
                for atom in residue:
                    dna_coords.append(atom.coord)
                    dna_elements.append((atom.element or atom.name[0]).strip().upper())
    return protein_coords, protein_elements, dna_coords, dna_elements


def compute_structure_metrics(complex_path: Path) -> Dict[str, float]:
    structure = parse_structure_file(complex_path)
    protein_coords, protein_elements, dna_coords, dna_elements = collect_atoms_by_type(structure)
    if not protein_coords or not dna_coords:
        return {
            "close_contacts": 0.0,
            "hbond_count": 0.0,
            "binding_burial_proxy": 0.0,
            "non_specific_interaction_score": 0.0,
        }
    p = np.asarray(protein_coords, dtype=float)
    close_contacts = 0
    hbonds = 0
    polar_mask = np.array([elem in {"N", "O"} for elem in protein_elements], dtype=bool)
    for idx, d_coord in enumerate(np.asarray(dna_coords, dtype=float)):
        dist = np.linalg.norm(p - d_coord, axis=1)
        close_contacts += int(np.sum(dist < 4.0))
        if dna_elements[idx] in {"N", "O"}:
            hbonds += int(np.sum((dist < 3.5) & polar_mask))
    burial = min(1.0, close_contacts / max(len(dna_coords) * 4, 1))
    nonspecific = min(1.0, close_contacts / max(hbonds + 1.0, 1.0) / 10.0)
    return {
        "close_contacts": float(close_contacts),
        "hbond_count": float(hbonds),
        "binding_burial_proxy": float(round(burial, 4)),
        "non_specific_interaction_score": float(round(nonspecific, 4)),
    }


def parse_multimodel_pdb(path: Path) -> Dict[int, Dict[str, np.ndarray]]:
    models: Dict[int, Dict[str, List[np.ndarray]]] = {}
    current_model = 0
    with path.open("r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if line.startswith("MODEL"):
                parts = line.split()
                current_model = int(parts[1]) if len(parts) > 1 and parts[1].isdigit() else current_model + 1
                models.setdefault(current_model, {"protein": [], "ligand": []})
            elif line.startswith(("ATOM", "HETATM")):
                models.setdefault(current_model, {"protein": [], "ligand": []})
                residue = line[17:20].strip()
                try:
                    xyz = np.array(
                        [float(line[30:38]), float(line[38:46]), float(line[46:54])],
                        dtype=float,
                    )
                except ValueError:
                    continue
                if residue in {"HOH", "WAT", "SOL"}:
                    continue
                bucket = "ligand" if residue in DNA_RESIDUES else "protein"
                models[current_model][bucket].append(xyz)
    parsed: Dict[int, Dict[str, np.ndarray]] = {}
    for model_idx, payload in models.items():
        if payload["protein"] and payload["ligand"]:
            parsed[model_idx] = {
                "protein": np.asarray(payload["protein"], dtype=float),
                "ligand": np.asarray(payload["ligand"], dtype=float),
            }
    return parsed


def count_contacts(protein_coords: np.ndarray, ligand_coords: np.ndarray, cutoff: float = 4.0) -> float:
    contacts = 0
    for lig in ligand_coords:
        contacts += int(np.sum(np.linalg.norm(protein_coords - lig, axis=1) < cutoff))
    return float(contacts)


def radius_of_gyration(coords: np.ndarray) -> float:
    center = coords.mean(axis=0)
    return float(np.sqrt(np.mean(np.sum((coords - center) ** 2, axis=1))) / 10.0)


def compute_md_metrics(md_pdb_path: Path) -> Dict[str, float]:
    models = parse_multimodel_pdb(md_pdb_path)
    if len(models) < 2:
        return {}
    first = models[min(models.keys())]
    last = models[max(models.keys())]
    start_dist = np.linalg.norm(first["protein"].mean(axis=0) - first["ligand"].mean(axis=0))
    end_dist = np.linalg.norm(last["protein"].mean(axis=0) - last["ligand"].mean(axis=0))
    geometric_drift = abs(end_dist - start_dist) / 10.0
    start_contacts = count_contacts(first["protein"], first["ligand"])
    end_contacts = count_contacts(last["protein"], last["ligand"])
    iface_stability = min(start_contacts, end_contacts) / max(start_contacts, end_contacts, 1.0)
    start_rg = radius_of_gyration(first["ligand"])
    end_rg = radius_of_gyration(last["ligand"])
    conform_penalty = abs(end_rg - start_rg)
    structural_stability = max(0.0, 1.0 - min(1.0, geometric_drift / 2.5) - min(1.0, conform_penalty / 1.5) * 0.5)
    return {
        "geometric_drift": round(float(geometric_drift), 4),
        "interface_contact_stability": round(float(iface_stability), 4),
        "conformational_penalty": round(float(conform_penalty), 4),
        "structural_stability_md": round(float(structural_stability), 4),
        "molecular_compactness": round(float(1.0 / max(end_rg, 1e-6)), 4),
    }


def load_optional_complex_metrics(path_value: object) -> Dict[str, float]:
    if pd.isna(path_value):
        return {}
    path = Path(str(path_value))
    return compute_structure_metrics(path) if path.exists() else {}


def load_optional_md_metrics(path_value: object) -> Dict[str, float]:
    if pd.isna(path_value):
        return {}
    path = Path(str(path_value))
    return compute_md_metrics(path) if path.exists() else {}


def merge_structure_inputs(base_df: pd.DataFrame, structure_df: Optional[pd.DataFrame]) -> pd.DataFrame:
    out = base_df.copy()
    if structure_df is not None:
        join_cols = [col for col in ["aptamer_id", "sequence"] if col in out.columns and col in structure_df.columns]
        if not join_cols:
            raise ValueError("structure_csv must share at least one of: aptamer_id, sequence")
        out = out.merge(structure_df, on=join_cols, how="left", suffixes=("", "_struct"))
    if "complex_path" in out.columns:
        complex_metrics = out["complex_path"].apply(load_optional_complex_metrics)
        out = pd.concat([out, pd.DataFrame(list(complex_metrics), index=out.index)], axis=1)
    if "md_pdb_path" in out.columns:
        md_metrics = out["md_pdb_path"].apply(load_optional_md_metrics)
        out = pd.concat([out, pd.DataFrame(list(md_metrics), index=out.index)], axis=1)
    return out


def compute_stage2_scores(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    defaults = {
        "af3_confidence": np.nan,
        "docking_score": np.nan,
        "close_contacts": np.nan,
        "hbond_count": np.nan,
        "binding_burial_proxy": np.nan,
        "mmgbsa_kcal": np.nan,
        "interface_contact_stability": np.nan,
        "geometric_drift": np.nan,
        "conformational_penalty": np.nan,
        "structural_stability_md": np.nan,
        "non_specific_interaction_score": np.nan,
    }
    for col, default in defaults.items():
        if col not in out.columns:
            out[col] = default
    scored = pd.DataFrame(index=out.index)
    scored["af3_norm"] = normalize_series(out["af3_confidence"], True).fillna(0.0)
    scored["dock_norm"] = normalize_series(out["docking_score"], False).fillna(0.0)
    scored["contacts_norm"] = normalize_series(out["close_contacts"], True).fillna(0.0)
    scored["hbonds_norm"] = normalize_series(out["hbond_count"], True).fillna(0.0)
    scored["burial_norm"] = normalize_series(out["binding_burial_proxy"], True).fillna(0.0)
    scored["mmgbsa_norm"] = normalize_series(out["mmgbsa_kcal"], False).fillna(0.0)
    scored["iface_norm"] = normalize_series(out["interface_contact_stability"], True).fillna(0.0)
    scored["drift_norm"] = normalize_series(out["geometric_drift"], False).fillna(0.0)
    scored["conform_norm"] = normalize_series(out["conformational_penalty"], False).fillna(0.0)
    scored["md_stability_norm"] = normalize_series(out["structural_stability_md"], True).fillna(0.0)
    scored["nonspecific_norm"] = normalize_series(out["non_specific_interaction_score"], False).fillna(0.0)
    out["structure_score"] = weighted_sum(
        scored,
        [
            ("af3_norm", 0.8),
            ("dock_norm", 0.9),
            ("contacts_norm", 1.0),
            ("hbonds_norm", 1.1),
            ("burial_norm", 0.8),
            ("mmgbsa_norm", 0.8),
            ("iface_norm", 1.1),
            ("drift_norm", 0.9),
            ("conform_norm", 0.7),
            ("md_stability_norm", 1.1),
            ("nonspecific_norm", 0.9),
        ],
    ).round(4)
    out["structure_ready"] = (
        out[["close_contacts", "hbond_count", "binding_burial_proxy"]].notna().any(axis=1)
        | out[["interface_contact_stability", "geometric_drift", "structural_stability_md"]].notna().any(axis=1)
    )
    return out


def calculate_mw_da(seq: str, modifications: Sequence[str]) -> float:
    mw = len(seq) * 330.0
    if "PEGylation" in set(modifications):
        mw += 20000.0
    return mw


def cellular_uptake_proxy(row: pd.Series, profile: ClinicalProfile) -> float:
    length = float(row["length"])
    gc = float(row["gc_content"])
    base = 0.35 if not profile.need_internalization else 0.15
    if 18 <= length <= 45:
        base += 0.25
    if 0.40 <= gc <= 0.65:
        base += 0.20
    if profile.formulation in {"nanoparticle", "conjugate"}:
        base += 0.25
    if "2'-O-methyl" in profile.selected_modifications:
        base += 0.05
    return min(1.0, base)


def nuclease_resistance_score(row: pd.Series, modifications: set, profile: ClinicalProfile) -> float:
    score = 0.25
    score += float(row["gc_content"]) * 0.25
    score += float(row["end_protection_score"]) * 0.20
    score += min(float(row["folding_ratio"]), 1.0) * 0.20
    if "2'-fluoro" in modifications:
        score += 0.15
    if "2'-O-methyl" in modifications:
        score += 0.18
    if "phosphorothioate" in modifications:
        score += 0.10
    score -= min(1.0, profile.serum_percent / 100.0) * 0.10
    return float(max(0.0, min(1.0, score)))


def molecular_size_compactness_score(row: pd.Series, modifications: set, profile: ClinicalProfile) -> float:
    length = float(row["length"])
    compactness = float(row.get("molecular_compactness", np.nan))
    compactness_term = 0.5 if np.isnan(compactness) else min(1.0, compactness)
    center = (profile.preferred_length_min + profile.preferred_length_max) / 2.0
    size_term = 1.0 - min(1.0, abs(length - center) / 50.0)
    if profile.administration_route == "iv" and "PEGylation" in modifications:
        size_term = min(1.0, size_term + 0.2)
    if calculate_mw_da(str(row["sequence"]), modifications) > 30000:
        size_term = min(1.0, size_term + 0.1)
    return float(max(0.0, min(1.0, 0.6 * size_term + 0.4 * compactness_term)))


def renal_clearance_risk(row: pd.Series, modifications: set, profile: ClinicalProfile) -> float:
    mw = calculate_mw_da(str(row["sequence"]), modifications)
    if profile.administration_route in {"intratumoral", "topical", "in_vitro"}:
        return 0.20
    if "PEGylation" in modifications:
        return 0.20
    if mw < 10000:
        return 0.90
    if mw < 30000:
        return 0.55
    return 0.25


def pk_score(row: pd.Series, modifications: set, profile: ClinicalProfile) -> float:
    nuclease = nuclease_resistance_score(row, modifications, profile)
    clearance = renal_clearance_risk(row, modifications, profile)
    compactness = molecular_size_compactness_score(row, modifications, profile)
    clearance_penalty = 0.4 if profile.exposure_goal in {"short", "local_short"} else 0.8
    return float(max(0.0, min(1.0, 0.45 * nuclease + 0.35 * compactness + 0.20 * (1.0 - clearance * clearance_penalty))))


def cpg_immunogenicity_risk(row: pd.Series, profile: ClinicalProfile) -> float:
    risk = min(1.0, float(row["cpg_count"]) / max(profile.max_cpg + 1.0, 1.0))
    if "2'-O-methyl" in profile.selected_modifications:
        risk *= 0.7
    if profile.use_case == "diagnostic":
        risk *= 0.5
    return float(max(0.0, min(1.0, risk)))


def off_target_binding_risk(row: pd.Series, profile: ClinicalProfile) -> float:
    blast = row.get("blast_match_score", np.nan)
    if not pd.isna(blast):
        return float(max(0.0, min(1.0, float(blast))))
    gc = float(row["gc_content"])
    cpg = float(row["cpg_count"])
    self_dimer = float(row["self_dimer_risk"])
    return float(max(0.0, min(1.0, 0.35 * self_dimer + 0.35 * max(0.0, gc - 0.55) * 2.0 + 0.30 * min(cpg / 4.0, 1.0))))


def aggregation_risk(row: pd.Series, profile: ClinicalProfile) -> float:
    self_dimer = float(row["self_dimer_risk"])
    g4_term = 0.25 if bool(row["has_g4"]) and not profile.allow_g4 else 0.0
    dose_term = min(0.35, profile.dose_nM / 1000.0)
    salt_term = min(0.25, profile.ionic_strength_mM / 500.0)
    return float(max(0.0, min(1.0, self_dimer * 0.45 + g4_term + dose_term + salt_term)))


def compute_stage3_scores(df: pd.DataFrame, profile: ClinicalProfile) -> pd.DataFrame:
    out = df.copy()
    modifications = set(profile.selected_modifications)
    out["cellular_uptake_proxy"] = out.apply(lambda row: cellular_uptake_proxy(row, profile), axis=1)
    out["nuclease_resistance_score"] = out.apply(lambda row: nuclease_resistance_score(row, modifications, profile), axis=1)
    out["molecular_size_compactness_score"] = out.apply(lambda row: molecular_size_compactness_score(row, modifications, profile), axis=1)
    out["renal_clearance_risk"] = out.apply(lambda row: renal_clearance_risk(row, modifications, profile), axis=1)
    out["pk_score"] = out.apply(lambda row: pk_score(row, modifications, profile), axis=1)
    out["cpg_immunogenicity_risk"] = out.apply(lambda row: cpg_immunogenicity_risk(row, profile), axis=1)
    out["off_target_binding_risk"] = out.apply(lambda row: off_target_binding_risk(row, profile), axis=1)
    out["aggregation_risk"] = out.apply(lambda row: aggregation_risk(row, profile), axis=1)
    scored = pd.DataFrame(index=out.index)
    scored["uptake_norm"] = normalize_series(out["cellular_uptake_proxy"], True).fillna(0.0)
    scored["nuclease_norm"] = normalize_series(out["nuclease_resistance_score"], True).fillna(0.0)
    scored["size_norm"] = normalize_series(out["molecular_size_compactness_score"], True).fillna(0.0)
    scored["pk_norm"] = normalize_series(out["pk_score"], True).fillna(0.0)
    scored["renal_norm"] = normalize_series(out["renal_clearance_risk"], False).fillna(0.0)
    scored["immune_norm"] = normalize_series(out["cpg_immunogenicity_risk"], False).fillna(0.0)
    scored["offtarget_norm"] = normalize_series(out["off_target_binding_risk"], False).fillna(0.0)
    scored["agg_norm"] = normalize_series(out["aggregation_risk"], False).fillna(0.0)
    out["clinical_context_score"] = weighted_sum(
        scored,
        [
            ("uptake_norm", 0.8),
            ("nuclease_norm", 1.2),
            ("size_norm", 0.8),
            ("pk_norm", 1.2),
            ("renal_norm", 1.1),
            ("immune_norm", 1.1),
            ("offtarget_norm", 1.0),
            ("agg_norm", 0.8),
        ],
    ).round(4)
    return out


def load_profile(profile_preset: Optional[str], profile_json: Optional[Path]) -> ClinicalProfile:
    if profile_json:
        return ClinicalProfile(**json.loads(profile_json.read_text(encoding="utf-8")))
    if profile_preset:
        if profile_preset not in PRESET_PROFILES:
            raise ValueError(f"Unknown profile preset: {profile_preset}")
        return PRESET_PROFILES[profile_preset]
    return PRESET_PROFILES["iv_systemic"]


def rank_candidates(
    input_csv: Path,
    output_dir: Path,
    top_k_stage1: int,
    top_k_stage2: int,
    top_k_final: int,
    structure_csv: Optional[Path] = None,
    profile: Optional[ClinicalProfile] = None,
) -> Dict[str, Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(input_csv).copy()
    if "sequence" not in df.columns:
        raise ValueError("input_csv must contain a 'sequence' column")
    if "aptamer_id" not in df.columns:
        df.insert(0, "aptamer_id", [f"cand_{i+1:04d}" for i in range(len(df))])

    stage1 = compute_stage1_metrics(df).sort_values("sequence_score", ascending=False).reset_index(drop=True)
    stage1_path = output_dir / "stage1_sequence_screening.csv"
    stage1.to_csv(stage1_path, index=False)

    structure_df = pd.read_csv(structure_csv).copy() if structure_csv else None
    stage2_input = stage1.head(top_k_stage1).copy()
    stage2 = compute_stage2_scores(merge_structure_inputs(stage2_input, structure_df))
    stage2 = stage2.sort_values(["structure_ready", "structure_score"], ascending=[False, False]).reset_index(drop=True)
    stage2_path = output_dir / "stage2_structure_screening.csv"
    stage2.to_csv(stage2_path, index=False)

    active_profile = profile or PRESET_PROFILES["iv_systemic"]
    profile_path = output_dir / "clinical_profile.json"
    profile_path.write_text(json.dumps(asdict(active_profile), indent=2), encoding="utf-8")

    stage3_input = stage2.head(top_k_stage2).copy()
    stage3 = compute_stage3_scores(stage3_input, active_profile)
    stage3["integrated_score"] = (
        stage3["sequence_score"] * 0.35
        + stage3["structure_score"].fillna(0.0) * 0.35
        + stage3["clinical_context_score"] * 0.30
    ).round(4)
    final = stage3.sort_values("integrated_score", ascending=False).head(top_k_final).reset_index(drop=True)
    final_path = output_dir / "final_ranked_candidates.csv"
    final.to_csv(final_path, index=False)

    summary_path = output_dir / "run_summary.json"
    summary_path.write_text(
        json.dumps(
            {
                "input_rows": int(len(df)),
                "stage1_kept": int(min(top_k_stage1, len(stage1))),
                "stage2_kept": int(min(top_k_stage2, len(stage2))),
                "final_kept": int(len(final)),
                "profile": active_profile.name,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    return {
        "stage1": stage1_path,
        "stage2": stage2_path,
        "final": final_path,
        "profile": profile_path,
        "summary": summary_path,
    }


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Three-stage late aptamer screening pipeline.")
    parser.add_argument("--input_csv", required=True, help="CSV with at least sequence column.")
    parser.add_argument("--output_dir", default="admet/results", help="Directory for generated reports.")
    parser.add_argument("--structure_csv", default="", help="Optional CSV with stage-2 structure or MD metrics.")
    parser.add_argument("--profile_preset", default="iv_systemic", choices=sorted(PRESET_PROFILES.keys()))
    parser.add_argument("--profile_json", default="", help="Optional JSON profile to override preset.")
    parser.add_argument("--top_k_stage1", type=int, default=50)
    parser.add_argument("--top_k_stage2", type=int, default=20)
    parser.add_argument("--top_k_final", type=int, default=10)
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    profile = load_profile(args.profile_preset, Path(args.profile_json) if args.profile_json else None)
    outputs = rank_candidates(
        input_csv=Path(args.input_csv),
        output_dir=Path(args.output_dir),
        top_k_stage1=args.top_k_stage1,
        top_k_stage2=args.top_k_stage2,
        top_k_final=args.top_k_final,
        structure_csv=Path(args.structure_csv) if args.structure_csv else None,
        profile=profile,
    )
    print("Late screening completed.")
    for key, path in outputs.items():
        print(f"  {key}: {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
