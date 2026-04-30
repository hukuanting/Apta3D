"""
13_generate_contrastive_negatives.py

Rigorous pocket-based hard-negative generation for contrastive learning.
Generates negative fragments and features consistent with the positive pipeline.

Pipeline:
1) Resolve per-sample protein structure (minimized protein preferred, AF3 complex fallback).
2) Run fpocket on full protein and select pockets by size (alpha spheres) and distance from positive site.
3) Slice fragments around pocket centers (15A radius).
4) Compute physical features (APBS, hydrophobicity, SASA, H-bond) on fragments.
5) Compute/Load ESM2 on full protein; map residue embeddings to fragment atoms.
6) Save negative graphs and a manifest for training.
"""

import os
import re
import sys
import json
import csv
import math
import hashlib
import logging
import shutil
import pickle
import subprocess
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import torch
from tqdm import tqdm
from Bio.PDB import PDBParser, MMCIFParser, PDBIO, Select, NeighborSearch
from Bio.SeqUtils import seq1
import time

# Project root and feature extraction imports
PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
FEATURE_LIB_PATH = PROJECT_ROOT / 'scripts' / 'feature_extraction'
sys.path.append(str(FEATURE_LIB_PATH))

from calculate_electric import calculate_electrostatics
from calculate_hydrophobicity import calculate_hydrophobicity
from calculate_sas import run_freesasa
from calculate_hydrogenbond import process_pqr_file
from calculate_pocket import detect_pockets

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

STANDARD_AA = set('ACDEFGHIKLMNPQRSTVWY')
DNA_RESNAMES = {'DA', 'DT', 'DC', 'DG', 'DI', 'A', 'T', 'C', 'G', 'U'}
APBS_EXE = None


class ProteinSelect(Select):
    def accept_residue(self, residue):
        if residue.id[0] != ' ':
            return False
        resname = residue.get_resname().strip().upper()
        try:
            aa = seq1(resname)
            return aa in STANDARD_AA
        except Exception:
            return False


class ResidueSelect(Select):
    def __init__(self, allowed_res_ids):
        self.allowed = allowed_res_ids

    def accept_residue(self, residue):
        chain_id = residue.get_parent().id
        res_id = residue.id
        return (chain_id, res_id) in self.allowed


def safe_mkdir(path: Path):
    path.mkdir(parents=True, exist_ok=True)


def get_safe_key(path: Path) -> str:
    h = hashlib.md5(str(path).lower().encode('utf-8')).hexdigest()[:10]
    return f"{path.stem}_{h}"


def load_mapping(mapping_csv: Path) -> pd.DataFrame:
    df = pd.read_csv(mapping_csv)
    required = {'sample_id', 'uniprot_id', 'protein_pdb_path', 'cif_filename'}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing required columns in mapping CSV: {missing}")
    return df


def resolve_protein_path(row, minimized_dir: Path, protein_dir: Path, af3_complex_dir: Path,
                         protein_cache_dir: Path) -> Tuple[str, Path, str]:
    """
    Returns (protein_type, protein_path, note)
    protein_type: 'minimized' | 'original' | 'af3_fallback' | 'missing'
    """
    protein_path = None
    note = ""

    # 1) Minimized protein from protein_pdb_path
    raw_path = Path(str(row['protein_pdb_path']))
    if raw_path.name.lower() == 'nan':
        raw_path = Path("")

    if raw_path.name:
        min_file = minimized_dir / f"{raw_path.stem}_minimized.pdb"
        if min_file.exists():
            return 'minimized', min_file, note
        if raw_path.exists():
            return 'original', raw_path, note

    # 2) AF3 fallback from cif_filename
    cif_name = str(row.get('cif_filename', '')).strip()
    if cif_name:
        cif_path = af3_complex_dir / cif_name
        if cif_path.exists():
            safe_mkdir(protein_cache_dir)
            out_pdb = protein_cache_dir / f"{row['sample_id']}_protein.pdb"
            if not out_pdb.exists():
                ok, reason = extract_protein_from_af3(cif_path, out_pdb)
                if not ok:
                    return 'missing', None, f"af3_extract_failed: {reason}"
            return 'af3_fallback', out_pdb, note

    return 'missing', None, "protein_not_found"


def extract_protein_from_af3(cif_path: Path, out_pdb: Path) -> Tuple[bool, str]:
    try:
        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure('af3', str(cif_path))
        io = PDBIO()
        io.set_structure(structure)
        io.save(str(out_pdb), ProteinSelect())
        return True, "ok"
    except Exception as e:
        return False, str(e)


def run_fpocket_docker(pdb_path: Path, output_dir: Path) -> bool:
    pdb_path = pdb_path.absolute()
    temp_dir = output_dir / f"fpocket_tmp_{pdb_path.stem}_{os.getpid()}"
    safe_mkdir(temp_dir)

    try:
        shutil.copy(pdb_path, temp_dir / pdb_path.name)
        cmd = [
            "docker", "run", "--rm",
            "-v", f"{temp_dir.absolute()}:/data",
            "fpocket/fpocket",
            "fpocket", "-f", f"/data/{pdb_path.name}"
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            logger.error(f"fpocket failed for {pdb_path.name}: {res.stderr}")
            return False

        fp_out = temp_dir / f"{pdb_path.stem}_out"
        if not fp_out.exists():
            logger.error(f"fpocket output missing: {fp_out}")
            return False

        target = output_dir / pdb_path.stem
        if target.exists():
            shutil.rmtree(target)
        shutil.move(str(fp_out), str(target))
        return True
    finally:
        if temp_dir.exists():
            shutil.rmtree(temp_dir, ignore_errors=True)


def ensure_fpocket(pdb_path: Path, fpocket_root: Path) -> Path:
    safe_mkdir(fpocket_root)
    out_dir = fpocket_root / pdb_path.stem
    if out_dir.exists():
        return out_dir
    ok = run_fpocket_docker(pdb_path, fpocket_root)
    return out_dir if ok and out_dir.exists() else None


def parse_fpocket_info(info_path: Path) -> Dict[str, Dict[str, float]]:
    """
    Parse fpocket *_info.txt and return per-pocket metrics:
    { pocket_id: {'alpha_spheres': int, 'volume': float, 'score': float, 'druggability': float} }
    """
    pocket_metrics: Dict[str, Dict[str, float]] = {}
    if not info_path.exists():
        return pocket_metrics

    current_id = None
    with open(info_path, 'r') as f:
        for line in f:
            line = line.rstrip()
            if line.lower().startswith('pocket') and ':' in line:
                # "Pocket 1 :"
                m = re.match(r'Pocket\s+(\d+)\s*:', line, re.IGNORECASE)
                if m:
                    current_id = f"pocket{m.group(1)}"
                    pocket_metrics[current_id] = {}
                continue

            if current_id is None:
                continue

            if ':' not in line:
                continue

            key, val = line.split(':', 1)
            key_l = key.strip().lower()
            val = val.strip()
            try:
                num = float(val.split()[0])
            except Exception:
                continue

            if key_l.startswith('number of alpha spheres'):
                pocket_metrics[current_id]['alpha_spheres'] = num
            elif key_l.startswith('mean alp. sph. solvent access'):
                pocket_metrics[current_id]['solvent_access'] = num
            elif key_l.startswith('mean alpha sphere radius'):
                pocket_metrics[current_id]['mean_alpha_radius'] = num
            elif key_l.startswith('volume'):
                pocket_metrics[current_id]['volume'] = num
            elif 'druggability' in key_l:
                pocket_metrics[current_id]['druggability'] = num
            elif key_l.startswith('score'):
                pocket_metrics[current_id]['score'] = num

    return pocket_metrics


def pocket_center(pocket_pdb: Path) -> np.ndarray:
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure('p', str(pocket_pdb))
    coords = [a.get_coord() for a in struct.get_atoms()]
    if not coords:
        return None
    return np.mean(coords, axis=0)


def get_positive_center(interface_pdb: Path) -> np.ndarray:
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure('pos', str(interface_pdb))
    coords = [a.get_coord() for a in struct.get_atoms()]
    if not coords:
        return None
    return np.mean(coords, axis=0)


def select_pockets(fpocket_dir: Path, pos_center: np.ndarray, min_alpha: int,
                   max_pockets: int, exclude_radius: float,
                   min_solvent_access: float) -> List[Dict]:
    pockets_dir = fpocket_dir / "pockets"
    if not pockets_dir.exists():
        return []

    # Parse main info file (e.g., <basename>_info.txt)
    info_file = fpocket_dir / f"{fpocket_dir.name}_info.txt"
    metrics_map = parse_fpocket_info(info_file) if info_file.exists() else {}

    candidates = []
    for pocket_pdb in pockets_dir.glob("pocket*_atm.pdb"):
        pocket_id = pocket_pdb.stem.replace('_atm', '')  # pocket1
        metrics = metrics_map.get(pocket_id, {})
        alpha = metrics.get('alpha_spheres', 0)
        if alpha < min_alpha:
            continue
        solvent_access = metrics.get('solvent_access', 0.0)
        if solvent_access < min_solvent_access:
            continue
        center = pocket_center(pocket_pdb)
        if center is None or pos_center is None:
            continue
        dist = float(np.linalg.norm(center - pos_center))
        if dist <= exclude_radius:
            continue
        candidates.append({
            'pocket_id': pocket_id,
            'center': center,
            'alpha_spheres': alpha,
            'solvent_access': solvent_access,
            'distance': dist
        })

    def score_fn(x):
        return 0.6 * x['alpha_spheres'] + 0.4 * (x['solvent_access'] * 100.0)

    candidates.sort(key=score_fn, reverse=True)
    return candidates[:max_pockets]


def slice_fragment(full_pdb: Path, center: np.ndarray, radius: float, out_pdb: Path) -> bool:
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure('full', str(full_pdb))
    ns = NeighborSearch(list(struct.get_atoms()))
    neighbors = ns.search(center, radius, level='R')
    allowed = set([(r.get_parent().id, r.id) for r in neighbors])
    if not allowed:
        return False
    io = PDBIO()
    io.set_structure(struct)
    io.save(str(out_pdb), ResidueSelect(allowed))
    return True


def build_res_map(protein_file: Path, out_pkl: Path) -> Dict[Tuple[str, int, str], int]:
    parser = PDBParser(QUIET=True) if protein_file.suffix.lower() != '.cif' else MMCIFParser(QUIET=True)
    struct = parser.get_structure('p', str(protein_file))
    res_map = {}
    idx = 0
    for model in struct:
        for chain in model:
            for res in chain:
                if res.id[0] != ' ':
                    continue
                try:
                    aa = seq1(res.get_resname().strip())
                    if aa not in STANDARD_AA:
                        continue
                except Exception:
                    continue
                icode = res.id[2].strip()
                res_map[(chain.id, res.id[1], icode)] = idx
                idx += 1

    with open(out_pkl, 'wb') as f:
        pickle.dump(res_map, f)
    return res_map


def load_res_map(res_map_pkl: Path) -> Dict:
    with open(res_map_pkl, 'rb') as f:
        return pickle.load(f)


def get_atom_features(atom, residue, electric, hydro, sasa, is_in_pocket, is_donor, is_acceptor):
    # Atom Type
    atom_types = ['C', 'N', 'O', 'S']
    atom_type_vec = [1 if atom.element == t else 0 for t in atom_types]
    atom_type_vec.append(1 if sum(atom_type_vec) == 0 else 0)

    # Residue Type
    aa_types = [
        'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
        'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR'
    ]
    resname = residue.get_resname().strip().upper()
    res_vec = [1 if resname == aa else 0 for aa in aa_types]
    res_vec.append(1 if sum(res_vec) == 0 else 0)

    return atom_type_vec + res_vec + [electric, hydro, sasa, float(is_in_pocket), float(is_donor), float(is_acceptor)]


def load_esm2_utils():
    import importlib.util
    esm_path = PROJECT_ROOT / 'scripts' / 'finetune' / '05_generate_esm2.py'
    spec = importlib.util.spec_from_file_location("esm2_utils", esm_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def ensure_esm2(esm2_utils, protein_file: Path, uniprot_id: str, esm2_dir: Path, model, batch_converter, device, repr_layer):
    esm2_dir.mkdir(parents=True, exist_ok=True)
    out_file = esm2_dir / f"{uniprot_id}_esm2.pt"
    if out_file.exists():
        return out_file
    res = esm2_utils.process_single_file(
        protein_file,
        esm2_dir,
        model,
        batch_converter,
        device,
        repr_layer,
        overlap=256,
        target_id=uniprot_id
    )
    if res.get('status') != 'success':
        raise RuntimeError(f"ESM2 failed for {uniprot_id}: {res.get('error')}")
    return out_file


def process_fragment(fragment_pdb: Path, inter_dir: Path, esm2_data: Dict, res_map: Dict, apbs_exe: str) -> Dict:
    """
    Compute physical + ESM2 features for a fragment. Returns torch graph dict.
    """
    stem = fragment_pdb.stem
    safe_mkdir(inter_dir)

    for d in ['pqr', 'electric', 'hydro', 'sasa', 'hbond', 'pocket']:
        safe_mkdir(inter_dir / d)

    # 1) Physical features
    if not apbs_exe:
        raise RuntimeError("APBS executable path is not set.")

    if not calculate_electrostatics(fragment_pdb, inter_dir / 'pqr', inter_dir / 'electric',
                                    apbs_exe=apbs_exe):
        raise RuntimeError(f"APBS failed: {fragment_pdb.name}")

    elec_pdb = inter_dir / 'electric' / f"{stem}_electric.pdb"
    hydro_pdb = inter_dir / 'hydro' / f"{stem}_hydro.pdb"
    sasa_pdb = inter_dir / 'sasa' / f"{stem}_sasa.pdb"
    pqr_file = inter_dir / 'pqr' / f"{stem}.pqr"

    calculate_hydrophobicity(fragment_pdb, hydro_pdb)
    run_freesasa(fragment_pdb, sasa_pdb)
    if pqr_file.exists():
        process_pqr_file(pqr_file, inter_dir / 'hbond')

    hbond_pkl = inter_dir / 'hbond' / f"{stem}_hbond.pkl"

    # 2) Pocket atoms on fragment (consistent with positive pipeline)
    pocket_atoms = set()
    pocket_dir = inter_dir / 'pocket'
    pocket_pkl = pocket_dir / f"{stem}_pocket_atoms.pkl"
    if not pocket_pkl.exists():
        detect_pockets(fragment_pdb, pocket_dir)
    if pocket_pkl.exists():
        try:
            with open(pocket_pkl, 'rb') as f:
                pocket_atoms = pickle.load(f)
        except Exception:
            pocket_atoms = set()

    # 3) Load feature PDBs
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure('f', str(fragment_pdb))
    m_elec = { (a.get_parent().id, a.name): a for a in parser.get_structure('e', str(elec_pdb)).get_atoms() }
    m_hydro = { (a.get_parent().id, a.name): a for a in parser.get_structure('h', str(hydro_pdb)).get_atoms() }
    m_sasa = { (a.get_parent().id, a.name): a for a in parser.get_structure('s', str(sasa_pdb)).get_atoms() }

    donors, acceptors = set(), set()
    if hbond_pkl.exists():
        try:
            with open(hbond_pkl, 'rb') as hf:
                hb = pickle.load(hf)
                donors, acceptors = hb.get('donors', set()), hb.get('acceptors', set())
        except Exception:
            donors, acceptors = set(), set()

    nodes, coords = [], []
    embedding = esm2_data['embedding']

    for chain in struct[0]:
        for res in chain:
            if res.id[0] != ' ':
                continue
            icode = res.id[2].strip()
            seq_idx = res_map.get((chain.id, res.id[1], icode))
            r_emb = embedding[seq_idx].tolist() if (seq_idx is not None and seq_idx < len(embedding)) else [0.0] * 640

            for atom in res:
                key = (res.id, atom.name)
                elec = m_elec[key].get_bfactor() if key in m_elec else 0.0
                hydro = m_hydro[key].get_bfactor() if key in m_hydro else 0.0
                sasa = m_sasa[key].get_bfactor() if key in m_sasa else 0.0
                is_in_pocket = atom.get_serial_number() in pocket_atoms
                is_donor = atom.get_serial_number() in donors
                is_acceptor = atom.get_serial_number() in acceptors
                feat = get_atom_features(atom, res, elec, hydro, sasa, is_in_pocket, is_donor, is_acceptor)
                nodes.append(feat + r_emb)
                coords.append(atom.get_coord())

    return {
        'x': torch.tensor(np.array(nodes, dtype=np.float32), dtype=torch.float),
        'pos': torch.tensor(np.array(coords, dtype=np.float32), dtype=torch.float)
    }


def process_fragment_task(args):
    frag_pdb, inter_dir, esm2_file, res_map_pkl, out_pt, apbs_exe = args
    if out_pt.exists():
        return ('skipped', str(out_pt))
    try:
        esm2_data = torch.load(esm2_file)
        with open(res_map_pkl, 'rb') as f:
            res_map = pickle.load(f)
        graph = process_fragment(frag_pdb, inter_dir, esm2_data, res_map, apbs_exe)
        torch.save(graph, out_pt)
        return ('ok', str(out_pt))
    except Exception as e:
        return ('error', f"{frag_pdb.name}: {e}")


def compute_full_surface_features(protein_file: Path, out_dir: Path) -> Dict[str, Path]:
    """
    Compute APBS electric, hydrophobicity, and SASA on full protein.
    Cached under out_dir.
    """
    safe_mkdir(out_dir)
    for d in ['pqr', 'electric', 'hydro', 'sasa']:
        safe_mkdir(out_dir / d)

    stem = protein_file.stem
    elec_pdb = out_dir / 'electric' / f"{stem}_electric.pdb"
    hydro_pdb = out_dir / 'hydro' / f"{stem}_hydro.pdb"
    sasa_pdb = out_dir / 'sasa' / f"{stem}_sasa.pdb"

    if not elec_pdb.exists():
        if not calculate_electrostatics(protein_file, out_dir / 'pqr', out_dir / 'electric',
                                        apbs_exe=APBS_EXE):
            raise RuntimeError(f"APBS failed: {protein_file.name}")

    if not hydro_pdb.exists():
        calculate_hydrophobicity(protein_file, hydro_pdb)

    if not sasa_pdb.exists():
        run_freesasa(protein_file, sasa_pdb)

    return {'electric': elec_pdb, 'hydro': hydro_pdb, 'sasa': sasa_pdb}


def select_surface_centers(sasa_pdb: Path, elec_pdb: Path, hydro_pdb: Path,
                           pos_center: np.ndarray, exclude_radius: float,
                           sasa_threshold: float, top_electro: int, top_hydro: int,
                           min_center_dist: float, existing_centers: List[np.ndarray]) -> List[np.ndarray]:
    """
    Select surface-exposed centers by high positive electrostatics and high hydrophobicity.
    """
    parser = PDBParser(QUIET=True)
    struct_sasa = parser.get_structure('sasa', str(sasa_pdb))
    struct_elec = parser.get_structure('elec', str(elec_pdb))
    struct_hydro = parser.get_structure('hydro', str(hydro_pdb))

    map_elec = {(a.get_parent().id, a.name): a for a in struct_elec.get_atoms()}
    map_hydro = {(a.get_parent().id, a.name): a for a in struct_hydro.get_atoms()}

    surface_atoms = []
    for atom in struct_sasa.get_atoms():
        if atom.get_bfactor() <= sasa_threshold:
            continue
        res = atom.get_parent()
        key = (res.id, atom.name)
        elec = map_elec.get(key).get_bfactor() if key in map_elec else 0.0
        hydro = map_hydro.get(key).get_bfactor() if key in map_hydro else 0.0
        coord = atom.get_coord()
        dist = float(np.linalg.norm(coord - pos_center))
        if dist <= exclude_radius:
            continue
        surface_atoms.append((coord, elec, hydro))

    def greedy_pick(candidates, n_pick):
        picks = []
        for coord, score in candidates:
            too_close = False
            for c in existing_centers + [p[0] for p in picks]:
                if np.linalg.norm(coord - c) < min_center_dist:
                    too_close = True
                    break
            if too_close:
                continue
            picks.append((coord, score))
            if len(picks) >= n_pick:
                break
        return [p[0] for p in picks]

    # Positive electrostatics (DNA is negative)
    elec_candidates = [(c, e) for (c, e, h) in surface_atoms if e > 0]
    elec_candidates.sort(key=lambda x: x[1], reverse=True)
    elec_centers = greedy_pick(elec_candidates, top_electro)

    # High hydrophobicity
    hydro_candidates = [(c, h) for (c, e, h) in surface_atoms]
    hydro_candidates.sort(key=lambda x: x[1], reverse=True)
    hydro_centers = greedy_pick(hydro_candidates, top_hydro)

    return elec_centers + hydro_centers


def main():
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--mapping_csv', default='data/finetune/processed/finetune_metadata_mapping.csv')
    parser.add_argument('--minimized_dir', default='data/finetune/processed/minimized_proteins')
    parser.add_argument('--protein_dir', default='data/finetune/protein_structures')
    parser.add_argument('--af3_complex_dir', default='data/finetune/af3_complexes')
    parser.add_argument('--interface_dir', default='data/finetune/processed/interface_fragments')
    parser.add_argument('--esm2_dir', default='data/finetune/processed/esm2')
    parser.add_argument('--output_root', default='data/finetune/processed/contrastive_v1')
    parser.add_argument('--apbs_exe', default=str(PROJECT_ROOT / "APBS-3.0.0_Windows/bin/apbs.exe"))
    parser.add_argument('--min_alpha_spheres', type=int, default=20)
    parser.add_argument('--pocket_top_k', type=int, default=20)
    parser.add_argument('--max_negatives', type=int, default=10)
    parser.add_argument('--exclude_radius', type=float, default=20.0)
    parser.add_argument('--slice_radius', type=float, default=15.0)
    parser.add_argument('--min_solvent_access', type=float, default=0.45)
    parser.add_argument('--sasa_threshold', type=float, default=5.0)
    parser.add_argument('--top_electro', type=int, default=5)
    parser.add_argument('--top_hydro', type=int, default=5)
    parser.add_argument('--min_center_dist', type=float, default=8.0)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--only_missing', action='store_true', help='Skip samples that already have neg graphs in manifest')
    parser.add_argument('--retry_failed_only', action='store_true', help='Only process samples marked as negatives_failed in existing manifest')
    parser.add_argument('--retry_slice_radius', type=float, default=None, help='Retry failed fragments with a smaller slice radius')
    parser.add_argument('--limit', type=int, default=None)
    args = parser.parse_args()

    global APBS_EXE
    APBS_EXE = args.apbs_exe

    mapping_csv = Path(args.mapping_csv)
    minimized_dir = Path(args.minimized_dir)
    protein_dir = Path(args.protein_dir)
    af3_complex_dir = Path(args.af3_complex_dir)
    interface_dir = Path(args.interface_dir)
    esm2_dir = Path(args.esm2_dir)
    output_root = Path(args.output_root)

    fpocket_root = output_root / "fpocket"
    protein_cache_dir = output_root / "protein_cache"
    fragment_dir = output_root / "neg_fragments"
    graph_dir = output_root / "neg_graphs"
    inter_root = output_root / "intermediate"
    res_map_dir = output_root / "residue_maps"
    surface_root = output_root / "full_surface"

    for d in [fpocket_root, protein_cache_dir, fragment_dir, graph_dir, inter_root, res_map_dir, surface_root]:
        safe_mkdir(d)

    df = load_mapping(mapping_csv)
    if args.limit:
        df = df.head(args.limit)

    # Prepare ESM2 utilities
    esm2_utils = load_esm2_utils()
    device = 'cuda' if torch.cuda.is_available() else 'cpu'
    model, _, batch_converter = esm2_utils.load_esm2_model('esm2_t30_150M_UR50D', device=device)
    repr_layer = 30

    # Resolve proteins
    protein_cache = {}
    for _, row in df.iterrows():
        sample_id = row['sample_id']
        p_type, p_path, note = resolve_protein_path(
            row, minimized_dir, protein_dir, af3_complex_dir, protein_cache_dir
        )
        protein_cache[sample_id] = {
            'type': p_type,
            'path': p_path,
            'note': note,
            'uniprot_id': str(row['uniprot_id']).strip()
        }

    # Precompute protein-level assets (fpocket, res_map, esm2)
    protein_assets = {}
    unique_proteins = {}
    for sid, info in protein_cache.items():
        if info['path'] is None:
            continue
        key = get_safe_key(info['path'])
        unique_proteins[key] = info['path']
        protein_assets[sid] = {'protein_key': key}

    logger.info(f"Unique proteins: {len(unique_proteins)}")

    # Build assets per protein
    for key, p_path in tqdm(unique_proteins.items(), desc="Protein assets"):
        fp_dir = ensure_fpocket(p_path, fpocket_root)
        if fp_dir is None:
            logger.error(f"fpocket failed: {p_path}")
        res_map_pkl = res_map_dir / f"{key}.pkl"
        if not res_map_pkl.exists():
            build_res_map(p_path, res_map_pkl)

    # ESM2 embeddings per UniProt ID
    esm2_cache = {}
    for sid, info in tqdm(protein_cache.items(), desc="ESM2"):
        if info['path'] is None:
            continue
        uniprot_id = info['uniprot_id']
        if not uniprot_id:
            continue
        if uniprot_id in esm2_cache:
            continue
        try:
            esm2_file = ensure_esm2(esm2_utils, info['path'], uniprot_id, esm2_dir, model, batch_converter, device, repr_layer)
            esm2_cache[uniprot_id] = esm2_file
        except Exception as e:
            logger.error(f"ESM2 failed for {uniprot_id}: {e}")

    # Main per-sample processing
    manifest_rows = []
    partial_path = output_root / "contrastive_manifest_partial.csv"
    if partial_path.exists():
        partial_path.unlink()

    # Load existing manifest if only_missing is set
    existing_done = set()
    existing_manifest = output_root / "contrastive_manifest.csv"
    df_base = None
    if args.only_missing or args.retry_failed_only:
        if existing_manifest.exists():
            try:
                df_base = pd.read_csv(existing_manifest)
                if args.retry_failed_only:
                    df_retry = df_base[df_base['status'] == 'negatives_failed']
                    existing_done = set(df_retry['sample_id'].astype(str).tolist())
                    logger.info(f"retry_failed_only enabled: targeting {len(existing_done)} failed samples.")
                else:
                    df_ok = df_base[(df_base['status'] == 'ok') & (df_base['num_negatives'] > 0)]
                    existing_done = set(df_ok['sample_id'].astype(str).tolist())
                    logger.info(f"only_missing enabled: skipping {len(existing_done)} samples already done.")
            except Exception as e:
                logger.warning(f"Failed to read existing manifest for only_missing: {e}")
    # If retry_failed_only, limit to failed samples only
    if args.retry_failed_only:
        if not existing_done:
            logger.warning("retry_failed_only: no failed samples found in existing manifest. Exiting.")
            return
        df = df[df['sample_id'].astype(str).isin(existing_done)].reset_index(drop=True)

    total = len(df)
    start_ts = time.time()
    ok_cnt = 0
    skip_cnt = 0
    err_cnt = 0
    for idx, row in tqdm(df.iterrows(), total=total, desc="Samples"):
        sample_id = row['sample_id']
        if args.only_missing and str(sample_id) in existing_done:
            row_status = "skipped_existing"
            fail_reason = "only_missing_skip"
            neg_graphs = []
            manifest_rows.append({
                'sample_id': sample_id,
                'uniprot_id': str(row['uniprot_id']).strip(),
                'protein_type': '',
                'protein_path': '',
                'pos_graph': '',
                'neg_graphs': '',
                'num_negatives': 0,
                'status': row_status,
                'note': fail_reason
            })
            skip_cnt += 1
            if (idx + 1) % 10 == 0 or (idx + 1) == total:
                pd.DataFrame(manifest_rows).to_csv(partial_path, index=False)
            if (idx + 1) % 5 == 0 or (idx + 1) == total:
                elapsed = time.time() - start_ts
                logger.info(
                    f"[{idx+1}/{total}] ok={ok_cnt} skip={skip_cnt} err={err_cnt} "
                    f"last={sample_id} negs=0 status={row_status} "
                    f"elapsed_min={elapsed/60.0:.1f}"
                )
            continue
        uniprot_id = str(row['uniprot_id']).strip()
        if uniprot_id.lower() == 'nan':
            uniprot_id = ""
        info = protein_cache.get(sample_id, {})
        p_path = info.get('path')
        p_type = info.get('type', 'missing')
        note = info.get('note', '')

        pos_graph = Path(f"data/finetune/processed/final_graphs/{sample_id}_interface.pt")
        interface_pdb = interface_dir / f"{sample_id}_interface.pdb"

        row_status = "ok"
        neg_graphs = []
        fail_reason = ""

        if p_path is None or not p_path.exists():
            row_status = "missing_protein"
            fail_reason = note or "missing_protein"
        elif not interface_pdb.exists():
            row_status = "missing_interface"
            fail_reason = "interface_pdb_missing"
        elif not pos_graph.exists():
            row_status = "missing_positive_graph"
            fail_reason = "pos_graph_missing"
        else:
            # Select pockets
            fp_dir = fpocket_root / p_path.stem
            if not fp_dir.exists():
                row_status = "fpocket_missing"
                fail_reason = "fpocket_missing"
                manifest_rows.append({
                    'sample_id': sample_id,
                    'uniprot_id': uniprot_id,
                    'protein_type': p_type,
                    'protein_path': str(p_path),
                    'pos_graph': str(pos_graph),
                    'neg_graphs': "",
                    'num_negatives': 0,
                    'status': row_status,
                    'note': fail_reason
                })
                continue

            pos_center = get_positive_center(interface_pdb)
            if pos_center is None:
                row_status = "pos_center_missing"
                fail_reason = "pos_center_missing"
                manifest_rows.append({
                    'sample_id': sample_id,
                    'uniprot_id': uniprot_id,
                    'protein_type': p_type,
                    'protein_path': str(p_path),
                    'pos_graph': str(pos_graph),
                    'neg_graphs': "",
                    'num_negatives': 0,
                    'status': row_status,
                    'note': fail_reason
                })
                continue
            pockets = select_pockets(
                fp_dir, pos_center,
                min_alpha=args.min_alpha_spheres,
                max_pockets=args.pocket_top_k,
                exclude_radius=args.exclude_radius,
                min_solvent_access=args.min_solvent_access
            )
            pocket_selected = len(pockets)

            # Load res_map and ESM2 (even if no pockets; allow surface-only)
            res_map_pkl = res_map_dir / f"{get_safe_key(p_path)}.pkl"
            if not res_map_pkl.exists():
                build_res_map(p_path, res_map_pkl)
            res_map = load_res_map(res_map_pkl)

            esm2_file = esm2_cache.get(uniprot_id)
            if not esm2_file or not Path(esm2_file).exists():
                row_status = "missing_esm2"
                fail_reason = "esm2_missing"
            else:
                # Start with pockets (may be empty)
                selected_centers = [p['center'] for p in pockets]

                # Always try surface electrostatics/hydrophobicity to fill (even if no pockets)
                if len(selected_centers) < args.max_negatives:
                    surf_dir = surface_root / get_safe_key(p_path)
                    try:
                        feats = compute_full_surface_features(p_path, surf_dir)
                        extra_centers = select_surface_centers(
                            feats['sasa'], feats['electric'], feats['hydro'],
                            pos_center=pos_center,
                            exclude_radius=args.exclude_radius,
                            sasa_threshold=args.sasa_threshold,
                            top_electro=args.top_electro,
                            top_hydro=args.top_hydro,
                            min_center_dist=args.min_center_dist,
                            existing_centers=selected_centers
                        )
                        selected_centers.extend(extra_centers)
                    except Exception as e:
                        logger.warning(f"{sample_id}: surface candidate failed: {e}")

                # Limit total negatives
                selected_centers = selected_centers[:args.max_negatives]

                if not selected_centers:
                    row_status = "no_centers"
                    fail_reason = "no_centers_after_filter"
                else:
                    fragment_tasks = []
                    for idx, center in enumerate(selected_centers):
                        frag_pdb = fragment_dir / f"{sample_id}__neg_{idx}.pdb"
                        if not frag_pdb.exists():
                            ok = slice_fragment(p_path, center, args.slice_radius, frag_pdb)
                            if not ok:
                                continue
                        inter_dir = inter_root / frag_pdb.stem
                        out_pt = graph_dir / f"{sample_id}__neg_{idx}.pt"
                        fragment_tasks.append((frag_pdb, inter_dir, esm2_file, res_map_pkl, out_pt, args.apbs_exe))

                    if fragment_tasks:
                        frag_ok = 0
                        frag_err = 0
                        if args.workers > 1:
                            from multiprocessing import Pool
                            with Pool(args.workers) as pool:
                                for status, payload in pool.imap_unordered(process_fragment_task, fragment_tasks):
                                    if status in ('ok', 'skipped'):
                                        neg_graphs.append(payload)
                                        frag_ok += 1
                                    elif status == 'error':
                                        logger.warning(payload)
                                        frag_err += 1
                        else:
                            for t in fragment_tasks:
                                status, payload = process_fragment_task(t)
                                if status in ('ok', 'skipped'):
                                    neg_graphs.append(payload)
                                    frag_ok += 1
                                elif status == 'error':
                                    logger.warning(payload)
                                    frag_err += 1
                    else:
                        frag_ok = 0
                        frag_err = 0

                    if not neg_graphs:
                        # Retry with smaller slice radius if configured
                        if args.retry_slice_radius and args.retry_slice_radius < args.slice_radius and fragment_tasks:
                            retry_tasks = []
                            for idx, center in enumerate(selected_centers):
                                frag_pdb = fragment_dir / f"{sample_id}__neg_{idx}_r{int(args.retry_slice_radius)}.pdb"
                                if not frag_pdb.exists():
                                    ok = slice_fragment(p_path, center, args.retry_slice_radius, frag_pdb)
                                    if not ok:
                                        continue
                                inter_dir = inter_root / frag_pdb.stem
                                out_pt = graph_dir / f"{sample_id}__neg_{idx}_r{int(args.retry_slice_radius)}.pt"
                                retry_tasks.append((frag_pdb, inter_dir, esm2_file, res_map_pkl, out_pt, args.apbs_exe))

                            if retry_tasks:
                                if args.workers > 1:
                                    from multiprocessing import Pool
                                    with Pool(args.workers) as pool:
                                        for status, payload in pool.imap_unordered(process_fragment_task, retry_tasks):
                                            if status in ('ok', 'skipped'):
                                                neg_graphs.append(payload)
                                            elif status == 'error':
                                                logger.warning(payload)
                                else:
                                    for t in retry_tasks:
                                        status, payload = process_fragment_task(t)
                                        if status in ('ok', 'skipped'):
                                            neg_graphs.append(payload)
                                        elif status == 'error':
                                            logger.warning(payload)

                        if not neg_graphs:
                            row_status = "negatives_failed"
                            fail_reason = f"no_negatives_generated pockets={pocket_selected} centers={len(selected_centers)} tasks={len(fragment_tasks)} ok={frag_ok} err={frag_err}"

        manifest_rows.append({
            'sample_id': sample_id,
            'uniprot_id': uniprot_id,
            'protein_type': p_type,
            'protein_path': str(p_path) if p_path else "",
            'pos_graph': str(pos_graph),
            'neg_graphs': ";".join(neg_graphs),
            'num_negatives': len(neg_graphs),
            'status': row_status,
            'note': fail_reason
        })

        # Progress logging + partial write
        if row_status == "ok":
            ok_cnt += 1
        elif row_status.startswith("missing"):
            skip_cnt += 1
        else:
            err_cnt += 1

        if (idx + 1) % 10 == 0 or (idx + 1) == total:
            pd.DataFrame(manifest_rows).to_csv(partial_path, index=False)

        if (idx + 1) % 5 == 0 or (idx + 1) == total:
            elapsed = time.time() - start_ts
            logger.info(
                f"[{idx+1}/{total}] ok={ok_cnt} skip={skip_cnt} err={err_cnt} "
                f"last={sample_id} negs={len(neg_graphs)} status={row_status} "
                f"elapsed_min={elapsed/60.0:.1f}"
            )

    manifest_path = output_root / "contrastive_manifest.csv"
    if args.retry_failed_only and df_base is not None:
        df_new = pd.DataFrame(manifest_rows)
        # Update only the retried sample_ids
        df_base = df_base.set_index('sample_id')
        df_new = df_new.set_index('sample_id')
        df_base.update(df_new)
        df_base.reset_index().to_csv(manifest_path, index=False)
    else:
        pd.DataFrame(manifest_rows).to_csv(manifest_path, index=False)
    logger.info(f"Saved manifest: {manifest_path}")


if __name__ == "__main__":
    main()
