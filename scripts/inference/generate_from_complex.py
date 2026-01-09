#!/usr/bin/env python
"""
generate_from_complex.py - Aptamer Sequence Generation from Protein Structure

This script generates aptamer candidate sequences for a target protein using 
the AptaGen-3D model. It supports multiple generation modes:
  - Sweep mode: Test multiple lengths and rank globally
  - Fixed length: Generate sequences of a specific length
  - Force full length: Ignore EOS and generate exact target length

Usage:
    python scripts/inference/generate_from_complex.py \\
        --complex_file "path/to/protein.cif" \\
        --checkpoint "checkpoints/finetune/best_model.pt" \\
        --output "candidates.csv" \\
        --sweep_mode --force_full_length

For dual-input mode (separate interface detection):
    python scripts/inference/generate_from_complex.py \\
        --complex_file "path/to/pure_protein.cif" \\
        --interface_complex "path/to/protein_dna_complex.cif" \\
        --checkpoint "checkpoints/finetune/best_model.pt" \\
        --output "candidates.csv" \\
        --sweep_mode --force_full_length --min_length 20
"""

import os
import sys
import shutil
import logging
import argparse
from pathlib import Path
from typing import Dict, Set, Tuple, List, Optional

import numpy as np
import torch
import torch.nn as nn
from tqdm import tqdm
from scipy.spatial.distance import cdist

from Bio.PDB import MMCIFParser, PDBParser, PDBIO, Select, ShrakeRupley
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1

# ============================================================================
# Configuration
# ============================================================================

# Add project root to path
PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.append(str(PROJECT_ROOT))

from scripts.modeling.core_models import AptaGen3DFinetune
from scripts.modeling.config import ModelConfig, ID_TO_NUCLEIC

# Logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

# External tools
APBS_EXE = r"APBS-3.0.0_Windows\bin\apbs.exe"

# DNA mapping (U -> T conversion)
NUCLEIC_DNA = {k: 'T' if v == 'U' else v for k, v in ID_TO_NUCLEIC.items()}

# Optional feature extraction imports
try:
    from scripts.feature_extraction.calculate_electric import calculate_electrostatics
    from scripts.feature_extraction.calculate_hydrogenbond import identify_hbond_features
    from scripts.feature_extraction.calculate_pocket import run_fpocket_docker, parse_pocket_atoms
    FEATURE_EXTRACTION_AVAILABLE = True
except ImportError:
    logger.warning("Feature extraction modules not available. Using fallbacks.")
    calculate_electrostatics = None
    identify_hbond_features = None
    run_fpocket_docker = None
    parse_pocket_atoms = None
    FEATURE_EXTRACTION_AVAILABLE = False

# ============================================================================
# Constants
# ============================================================================

AA_HYDROPHOBICITY = {
    'ALA': 1.8, 'ARG': -4.5, 'ASN': -3.5, 'ASP': -3.5, 'CYS': 2.5,
    'GLN': -3.5, 'GLU': -3.5, 'GLY': -0.4, 'HIS': -3.2, 'ILE': 4.5,
    'LEU': 3.8, 'LYS': -3.9, 'MET': 1.9, 'PHE': 2.8, 'PRO': -1.6,
    'SER': -0.8, 'THR': -0.7, 'TRP': -0.9, 'TYR': -1.3, 'VAL': 4.2,
    # Protonation variants
    'HID': -3.2, 'HIE': -3.2, 'HIP': -3.2,
    'ASH': -3.5, 'GLH': -3.5, 'LYN': -3.9, 'CYX': 2.5
}

AA_CHARGE = {
    'ARG': 1.0, 'LYS': 1.0, 'HIS': 0.5,
    'ASP': -1.0, 'GLU': -1.0,
    'HIP': 1.0, 'HIE': 0.0, 'HID': 0.0,
    'ASH': 0.0, 'GLH': 0.0
}

DNA_RESNAMES = {'DA', 'DT', 'DC', 'DG', 'DI', 'A', 'T', 'C', 'G', 'U'}

# ============================================================================
# Helper Functions
# ============================================================================

def cleanup_temp_dir(path: Path) -> None:
    """Safely remove a temporary directory."""
    try:
        if path.exists():
            shutil.rmtree(path, ignore_errors=True)
    except Exception:
        pass


def calculate_physics_features(structure, temp_dir: str = "temp_physics") -> Tuple[List[float], Set[int], Set[int]]:
    """
    Calculate electrostatic and H-bond features using APBS/PQR.
    
    Returns:
        Tuple of (charges, donor_serials, acceptor_serials)
    """
    atoms = list(structure.get_atoms())
    fallback_charges = [
        AA_CHARGE.get(atom.get_parent().get_resname().strip().upper(), 0.0) 
        if atom.name == 'CA' else 0.0 
        for atom in atoms
    ]
    
    if calculate_electrostatics is None:
        return fallback_charges, set(), set()
    
    temp_path = Path(temp_dir)
    try:
        cleanup_temp_dir(temp_path)
        temp_path.mkdir(exist_ok=True, parents=True)
        
        # Save structure
        pdb_path = temp_path / "query.pdb"
        io = PDBIO()
        io.set_structure(structure)
        io.save(str(pdb_path))
        
        pqr_dir = temp_path / "pqr"
        elec_dir = temp_path / "elec"
        
        logger.info("Running APBS & H-Bond analysis...")
        success = calculate_electrostatics(
            pdb_file=pdb_path,
            pqr_output_dir=pqr_dir,
            electric_output_dir=elec_dir,
            apbs_exe=os.path.abspath(APBS_EXE)
        )
        
        if not success:
            return fallback_charges, set(), set()
        
        # Map charges from output PDB
        charges = []
        out_pdb = elec_dir / "query_electric.pdb"
        if out_pdb.exists():
            parser = PDBParser(QUIET=True)
            elec_struct = parser.get_structure("elec", str(out_pdb))
            elec_atom_map = {
                (a.get_parent().get_parent().id, a.get_parent().id, a.name): a.get_bfactor()
                for a in elec_struct.get_atoms()
            }
            charges = [
                elec_atom_map.get((a.get_parent().get_parent().id, a.get_parent().id, a.name), 0.0)
                for a in atoms
            ]
        
        # Identify H-bonds from PQR
        donors, acceptors = set(), set()
        pqr_file = pqr_dir / "query.pqr"
        if pqr_file.exists() and identify_hbond_features:
            donors, acceptors = identify_hbond_features(pqr_file)
        
        return charges if charges else fallback_charges, donors, acceptors
        
    except Exception as e:
        logger.error(f"Physics calculation error: {e}")
        return fallback_charges, set(), set()
    finally:
        cleanup_temp_dir(temp_path)


def detect_pocket_atoms(structure, temp_dir: str = "temp_fpocket") -> Set[int]:
    """Detect pocket atoms using fpocket (Docker-based)."""
    if run_fpocket_docker is None:
        return set()
    
    temp_path = Path(temp_dir)
    try:
        cleanup_temp_dir(temp_path)
        temp_path.mkdir(parents=True, exist_ok=True)
        
        cropped_pdb = temp_path / "cropped_interface.pdb"
        io = PDBIO()
        io.set_structure(structure)
        io.save(str(cropped_pdb))
        
        logger.info("Running fpocket for pocket detection...")
        if run_fpocket_docker(cropped_pdb, temp_path):
            pocket_atoms = parse_pocket_atoms(temp_path / "cropped_interface")
            logger.info(f"fpocket detected {len(pocket_atoms)} pocket atoms.")
            return pocket_atoms
        else:
            logger.warning("fpocket failed. Using distance-based fallback.")
            return set()
    except Exception as e:
        logger.warning(f"fpocket error: {e}. Using distance-based fallback.")
        return set()
    finally:
        cleanup_temp_dir(temp_path)


def get_interface_residues(structure, dist_cutoff: float = 5.0) -> Tuple[Set[Tuple], List]:
    """
    Identify protein residues at the DNA-protein interface.
    
    Returns:
        Tuple of (interface_residue_ids, all_protein_atoms)
    """
    model = structure[0]
    protein_atoms, dna_atoms = [], []
    
    for chain in model:
        for res in chain:
            resname = res.get_resname().strip().upper()
            is_dna = resname in DNA_RESNAMES or (len(resname) == 2 and resname[0] == 'D' and resname[1] in 'ATCG')
            
            if is_dna:
                dna_atoms.extend(res.get_atoms())
            elif is_aa(res, standard=True):
                protein_atoms.extend(res.get_atoms())
    
    if not dna_atoms or not protein_atoms:
        return set(), protein_atoms
    
    # Calculate distances
    p_coords = np.array([a.get_coord() for a in protein_atoms])
    d_coords = np.array([a.get_coord() for a in dna_atoms])
    dists = cdist(p_coords, d_coords)
    contact_mask = dists.min(axis=1) < dist_cutoff
    
    interface_ids = {
        (protein_atoms[i].get_parent().get_parent().id, protein_atoms[i].get_parent().id)
        for i in np.where(contact_mask)[0]
    }
    
    return interface_ids, protein_atoms


def crop_structure(structure, residue_ids: Set[Tuple]):
    """Crop structure to include only specified residues."""
    class ResSelect(Select):
        def accept_residue(self, residue):
            return (residue.get_parent().id, residue.id) in residue_ids
    
    temp_name = f"temp_crop_{os.getpid()}.pdb"
    try:
        io = PDBIO()
        io.set_structure(structure)
        io.save(temp_name, ResSelect())
        parser = PDBParser(QUIET=True)
        return parser.get_structure('cropped', temp_name)
    finally:
        if os.path.exists(temp_name):
            os.remove(temp_name)


def get_atom_features(atom, residue, electric: float, hydro: float, sasa: float,
                      is_pocket: float, is_donor: float, is_acceptor: float) -> List[float]:
    """Compute 31-dimensional atom feature vector."""
    # Atom type (5 dims)
    atom_types = ['C', 'N', 'O', 'S']
    atom_vec = [1.0 if atom.element == t else 0.0 for t in atom_types]
    atom_vec.append(1.0 if sum(atom_vec) == 0 else 0.0)
    
    # Residue type (20 dims)
    aa_types = [
        'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
        'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR'
    ]
    resname = residue.get_resname().strip().upper()
    res_vec = [1.0 if resname == aa else 0.0 for aa in aa_types]
    res_vec.append(1.0 if sum(res_vec) == 0 else 0.0)
    
    # Physical features (6 dims)
    return atom_vec + res_vec + [electric, hydro, sasa, is_pocket, is_donor, is_acceptor]


def compute_esm_embedding(sequence: str, device: torch.device) -> torch.Tensor:
    """Compute ESM-2 embedding for protein sequence."""
    try:
        import esm
        model_esm, alphabet = esm.pretrained.esm2_t30_150M_UR50D()
        batch_converter = alphabet.get_batch_converter()
        model_esm.eval().to(device)
        
        _, _, batch_tokens = batch_converter([("target", sequence)])
        batch_tokens = batch_tokens.to(device)
        
        with torch.no_grad():
            results = model_esm(batch_tokens, repr_layers=[30])
        
        return results["representations"][30][0, 1:-1]  # Remove special tokens
    except Exception as e:
        logger.warning(f"ESM embedding failed: {e}. Using zeros.")
        return torch.zeros(len(sequence), 640).to(device)


def build_knn_graph(pos: torch.Tensor, k: int) -> torch.Tensor:
    """Build k-nearest neighbor graph from coordinates."""
    dist = torch.cdist(pos, pos)
    _, indices = dist.topk(min(k + 1, len(pos)), largest=False)
    
    N = len(pos)
    source = indices.flatten()
    target = torch.arange(N, device=pos.device).repeat_interleave(indices.size(1))
    mask = source != target
    
    return torch.stack([source[mask], target[mask]], dim=0)


def score_sequence(seq_tensor: torch.Tensor, model: nn.Module, 
                   p_enc: torch.Tensor, p_mask: torch.Tensor,
                   loss_fn: nn.Module) -> Tuple[float, str]:
    """
    Score a generated sequence using perplexity.
    
    Returns:
        Tuple of (score, sequence_string)
    """
    ids = seq_tensor[0].tolist()
    
    # Truncate at EOS if present
    try:
        eos_idx = ids.index(2)
        seq_tensor = seq_tensor[:, :eos_idx + 1]
    except ValueError:
        pass
    
    if seq_tensor.size(1) <= 1:
        return None, ""
    
    # Compute perplexity
    inp = seq_tensor[:, :-1]
    tgt = seq_tensor[:, 1:]
    logits = model.decoder(inp, p_enc, None, p_mask)
    loss = loss_fn(logits.reshape(-1, logits.size(-1)), tgt.flatten())
    perplexity = torch.exp(loss.mean()).item()
    
    # Convert to sequence string
    seq_str = "".join([NUCLEIC_DNA.get(idx, 'N') for idx in ids if idx not in [0, 1, 2]])
    
    return -perplexity, seq_str  # Negative perplexity (higher is better)


# ============================================================================
# Main Generation Function
# ============================================================================

def generate(args):
    """Main generation pipeline."""
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    logger.info(f"Using device: {device}")
    
    # 1. Load Structure
    mmcif_parser = MMCIFParser(QUIET=True)
    try:
        structure = mmcif_parser.get_structure('complex', args.complex_file)
    except Exception as e:
        logger.error(f"Failed to load structure: {e}")
        return
    
    # 2. Extract Protein Sequence
    logger.info("Extracting protein sequence for ESM2...")
    full_seq, res_to_idx = "", {}
    idx_counter = 0
    
    for chain in structure[0]:
        residues = list(chain)
        aa_count = sum(1 for r in residues if is_aa(r, standard=True))
        
        if len(residues) > 5 and (aa_count / max(len(residues), 1)) > 0.8:
            for res in residues:
                if is_aa(res, standard=True):
                    full_seq += seq1(res.get_resname().strip().upper())
                    res_to_idx[(chain.id, res.id)] = idx_counter
                    idx_counter += 1
    
    if not full_seq:
        logger.error("No protein sequence found!")
        return
    
    # 3. Compute ESM Embedding
    full_esm = compute_esm_embedding(full_seq, device)
    
    # 4. Identify Interface
    interface_source = structure
    if args.interface_complex:
        logger.info(f"Using separate complex for interface: {args.interface_complex}")
        try:
            interface_source = mmcif_parser.get_structure('interface', args.interface_complex)
        except Exception as e:
            logger.error(f"Failed to load interface complex: {e}")
            return
    
    interface_ids, _ = get_interface_residues(interface_source, args.context_cutoff)
    if not interface_ids:
        logger.error("No interface residues found!")
        return
    
    # 5. Crop and Extract Features
    cropped = crop_structure(structure, interface_ids)
    charges, donors, acceptors = calculate_physics_features(cropped)
    pocket_atoms = detect_pocket_atoms(cropped)
    
    # Fallback to distance-based pocket detection
    use_distance_pocket = len(pocket_atoms) == 0
    if use_distance_pocket:
        pocket_ids, _ = get_interface_residues(structure, args.pocket_cutoff)
    
    # Compute SASA
    sr = ShrakeRupley()
    try:
        sr.compute(cropped, level='A')
    except Exception:
        pass
    
    # Build feature tensors
    all_atoms = list(cropped.get_atoms())
    
    # Validate charges
    if len(charges) != len(all_atoms):
        logger.warning(f"Charge count mismatch. Using fallback.")
        charges = [
            AA_CHARGE.get(a.get_parent().get_resname().strip().upper(), 0.0)
            if a.name == 'CA' else 0.0 for a in all_atoms
        ]
    
    coords, node_feats, esm_feats = [], [], []
    
    for i, atom in enumerate(all_atoms):
        res = atom.get_parent()
        if not is_aa(res, standard=True):
            continue
        
        coords.append(atom.get_coord())
        
        resname = res.get_resname().strip().upper()
        serial = atom.get_serial_number()
        
        is_pocket = 1.0
        if use_distance_pocket:
            is_pocket = 1.0 if (res.get_parent().id, res.id) in pocket_ids else 0.0
        else:
            is_pocket = 1.0 if serial in pocket_atoms else 0.0
        
        feat = get_atom_features(
            atom, res,
            electric=charges[i],
            hydro=AA_HYDROPHOBICITY.get(resname, 0.0),
            sasa=getattr(atom, 'sasa', 0.0) / 10.0,
            is_pocket=is_pocket,
            is_donor=1.0 if serial in donors else 0.0,
            is_acceptor=1.0 if serial in acceptors else 0.0
        )
        node_feats.append(feat)
        
        key = (res.get_parent().id, res.id)
        if key in res_to_idx and res_to_idx[key] < len(full_esm):
            esm_feats.append(full_esm[res_to_idx[key]])
        else:
            esm_feats.append(torch.zeros(640, device=device))
    
    # Build tensors
    x_phys = torch.tensor(node_feats, dtype=torch.float, device=device)
    x_esm = torch.stack(esm_feats)
    pos = torch.tensor(np.array(coords), dtype=torch.float, device=device)
    x = torch.cat([x_esm, x_phys], dim=1)
    edge_index = build_knn_graph(pos, args.knn_k)
    batch_idx = torch.zeros(x.size(0), dtype=torch.long, device=device)
    
    # 6. Load Model
    ckpt = torch.load(args.checkpoint, map_location=device, weights_only=False)
    model = AptaGen3DFinetune(ModelConfig()).to(device)
    try:
        model.load_state_dict(ckpt['model_state_dict'])
    except Exception:
        model.load_state_dict(ckpt['model_state_dict'], strict=False)
    model.eval()
    
    # 7. Determine Generation Strategy
    if args.sweep_mode:
        lengths = range(args.min_length, args.max_len + 1)
        samples_per_len = 10
        mode_str = f"Sweep {args.min_length}-{args.max_len}mer"
    elif args.fixed_length:
        lengths = [args.fixed_length]
        samples_per_len = 20
        mode_str = f"Fixed {args.fixed_length}mer"
    else:
        lengths = [args.max_len]
        samples_per_len = 50
        mode_str = f"Max {args.max_len}mer"
    
    logger.info(f"Starting Generation: {mode_str}")
    
    # 8. Generate Sequences
    loss_fn = nn.CrossEntropyLoss(reduction='none')
    best_results = []
    
    with torch.no_grad():
        # Predict target Kd
        try:
            p_enc, p_mask = model.protein_encoder(x, edge_index, batch_idx, None, 1)
            p_pool = (p_enc * p_mask.unsqueeze(-1)).sum(1) / p_mask.sum(1, keepdim=True).clamp(min=1)
            pred_kd = 10 ** model.affinity_head(p_pool).item()
            logger.info(f"Predicted Target Kd: {pred_kd:.2f} nM")
        except Exception:
            p_enc, p_mask = model.protein_encoder(x, edge_index, batch_idx, None, 1)
        
        # Generate for each length
        for L in tqdm(lengths, desc="Generating"):
            scores_L = []
            
            for _ in range(samples_per_len):
                try:
                    seq_tensor = model.generate(
                        x, edge_index, batch_idx,
                        max_len=L,
                        top_k=args.top_k,
                        top_p=args.top_p,
                        force_full_length=args.force_full_length
                    )
                    
                    if seq_tensor.size(1) < 2:
                        continue
                    
                    score, seq_str = score_sequence(seq_tensor, model, p_enc, p_mask, loss_fn)
                    
                    if score is not None and len(seq_str) >= args.min_length:
                        scores_L.append((score, len(seq_str), seq_str))
                        
                except Exception:
                    continue
            
            if scores_L:
                best_results.append(max(scores_L, key=lambda x: x[0]))
    
    # 9. Output Results
    if not best_results:
        logger.error("No valid sequences generated!")
        return
    
    best_results.sort(key=lambda x: x[0], reverse=True)
    top_n = best_results[:args.num_sequences]
    
    print("\n" + "=" * 60)
    print(f"TOP {len(top_n)} CANDIDATES ({mode_str})")
    print("=" * 60)
    for i, (score, length, seq) in enumerate(top_n):
        print(f"RANK_{i+1} (Len {length}): {seq} | Score: {score:.4f}")
    
    # Save results
    with open(args.output, 'w') as f:
        f.write("rank,score,length,sequence\n")
        for i, (score, length, seq) in enumerate(top_n):
            f.write(f"{i+1},{score:.4f},{length},{seq}\n")
    logger.info(f"Results saved to: {args.output}")
    
    # Save sweep log
    if args.sweep_mode:
        best_results.sort(key=lambda x: x[1])  # Sort by length
        log_path = args.output.replace('.csv', '_sweep_log.csv')
        with open(log_path, 'w') as f:
            f.write("length,best_score,best_sequence\n")
            for score, length, seq in best_results:
                f.write(f"{length},{score:.4f},{seq}\n")
        logger.info(f"Sweep log saved to: {log_path}")


# ============================================================================
# CLI Entry Point
# ============================================================================

def parse_args():
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(
        description="Generate aptamer sequences for a target protein",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__
    )
    
    # Required arguments
    parser.add_argument('--complex_file', required=True,
                        help='Path to protein structure file (CIF format)')
    parser.add_argument('--checkpoint', required=True,
                        help='Path to model checkpoint')
    
    # Output
    parser.add_argument('--output', default='aptamer_candidates.csv',
                        help='Output CSV file path')
    parser.add_argument('--num_sequences', type=int, default=5,
                        help='Number of top sequences to output')
    
    # Generation mode
    parser.add_argument('--sweep_mode', action='store_true',
                        help='Sweep multiple lengths and rank globally')
    parser.add_argument('--fixed_length', type=int, default=None,
                        help='Generate sequences of fixed length')
    parser.add_argument('--force_full_length', action='store_true',
                        help='Ignore EOS and generate exact target length')
    
    # Length parameters
    parser.add_argument('--min_length', type=int, default=20,
                        help='Minimum sequence length (default: 20)')
    parser.add_argument('--max_len', type=int, default=80,
                        help='Maximum sequence length (default: 80)')
    
    # Sampling parameters
    parser.add_argument('--top_k', type=int, default=10,
                        help='Top-k sampling parameter')
    parser.add_argument('--top_p', type=float, default=0.95,
                        help='Nucleus sampling probability')
    
    # Structure parameters
    parser.add_argument('--interface_complex', default=None,
                        help='Separate complex for interface detection (dual-input mode)')
    parser.add_argument('--context_cutoff', type=float, default=15.0,
                        help='Context region cutoff distance (Å)')
    parser.add_argument('--pocket_cutoff', type=float, default=5.0,
                        help='Pocket region cutoff distance (Å)')
    parser.add_argument('--knn_k', type=int, default=30,
                        help='K for KNN graph construction')
    
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()
    generate(args)
