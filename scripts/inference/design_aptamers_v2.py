"""
design_aptamers_v2.py - AptaGen-3D SOTA Design & Inference Engine

This script implements the complete pipeline for rational aptamer design:
1. Protein Preprocessing (Clean, Minimize, Patch Extraction)
2. Feature Engineering (APBS, ESM-2, Physics)
3. Generative Design (Autoregressive sampling with Temperature/Top-P)
4. Multi-objective Ranking (Kd + Specificity + Validity)
"""

import os
import sys
import shutil

# Fix for OpenMP runtime conflict
os.environ['KMP_DUPLICATE_LIB_OK'] = 'TRUE'

import logging
import argparse
import subprocess
import torch
import torch.nn.functional as F
import numpy as np
import pandas as pd
from pathlib import Path
from tqdm import tqdm
from Bio.PDB import PDBParser, MMCIFParser, PDBIO, Select, NeighborSearch, Superimposer, PPBuilder
from Bio import pairwise2

# Initialize logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)
logger.info(">>> AptaGen-3D Design Engine Initializing...")
# Setup Project Paths
PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.append(str(PROJECT_ROOT))

# Import core model components
try:
    from scripts.modeling.core_models import AptaGen3DFinetune
    from scripts.modeling.config import FinetuneConfig, NUCLEIC_ACID_VOCAB, ID_TO_NUCLEIC
    # Import local processing tools
    from scripts.finetune.negatives.extract_negative_pockets import detect_pockets_python, get_pocket_centers, run_fpocket, extract_residues_around_points
except ImportError as e:
    logger.error(f"CRITICAL IMPORT ERROR: {e}")
    sys.exit(1)

# Logging already initialized above

# ============================================================================
# Dynamic Module Loading (Handling numbered scripts)
# ============================================================================
import importlib.util

def load_module(name, rel_path):
    file_path = PROJECT_ROOT / rel_path
    if not file_path.exists():
        raise FileNotFoundError(f"Script not found: {file_path}")
    
    spec = importlib.util.spec_from_file_location(name, str(file_path))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[f"scripts.finetune.{name}"] = mod
    spec.loader.exec_module(mod)
    return mod

# Load preprocessing scripts
try:
    mod_clean = load_module("clean", "scripts/finetune/01_clean_proteins.py")
    mod_min = load_module("minimize", "scripts/finetune/02_minimize_proteins.py")
    mod_feat = load_module("features", "scripts/finetune/04_extract_features.py")
    mod_esm = load_module("esm", "scripts/finetune/05_generate_esm2.py")
    mod_int = load_module("integrate", "scripts/finetune/06_integrate_features.py")
except Exception as e:
    logger.error(f"Failed to load preprocessing modules: {e}")
    sys.exit(1)

# ============================================================================
# Preprocessing & Feature Extraction
# ============================================================================

def align_and_transform_point(ref_structure, tgt_structure, point):
    """
    Align ref_structure to tgt_structure and transform a point from ref space to tgt space.
    Uses CA atoms and robust sequence alignment.
    """
    logger.info("Performing structural alignment to map interface center...")
    ppb = PPBuilder()
    
    # 1. Extract peptides and CA atoms
    ref_peptides = ppb.build_peptides(ref_structure)
    tgt_peptides = ppb.build_peptides(tgt_structure)
    
    if not ref_peptides or not tgt_peptides:
        logger.warning("Could not build peptides for alignment.")
        return point

    ref_ca = []
    ref_seq = ""
    for pp in ref_peptides:
        ref_seq += str(pp.get_sequence())
        for res in pp:
            if 'CA' in res: ref_ca.append(res['CA'])
            
    tgt_ca = []
    tgt_seq = ""
    for pp in tgt_peptides:
        tgt_seq += str(pp.get_sequence())
        for res in pp:
            if 'CA' in res: tgt_ca.append(res['CA'])
        
    if not ref_ca or not tgt_ca:
        logger.warning("No CA atoms found for alignment.")
        return point
        
    # 2. Sequence Alignment (Global with gap penalties)
    try:
        # Using globalms for better control over gaps if sequences are partially different
        alignments = pairwise2.align.globalms(ref_seq, tgt_seq, 2, -1, -0.5, -0.1)
        if not alignments:
            logger.warning("Sequence alignment failed.")
            return point
        best_aln = alignments[0]
        ref_aln, tgt_aln = best_aln[0], best_aln[1]
    except Exception as e:
        logger.warning(f"Alignment error: {e}")
        return point
    
    # 3. Map matched CA atoms
    matched_ref = []
    matched_tgt = []
    r_idx, t_idx = 0, 0
    for r_char, t_char in zip(ref_aln, tgt_aln):
        if r_char != '-' and t_char != '-':
            if r_idx < len(ref_ca) and t_idx < len(tgt_ca):
                matched_ref.append(ref_ca[r_idx])
                matched_tgt.append(tgt_ca[t_idx])
        if r_char != '-': r_idx += 1
        if t_char != '-': t_idx += 1
        
    if len(matched_ref) < 10: # Require at least 10 matching CA atoms for a reliable fit
        logger.warning(f"Insufficient matches ({len(matched_ref)}) for reliable alignment.")
        return point
        
    # 4. Superimpose and Transform
    try:
        si = Superimposer()
        si.set_atoms(matched_tgt, matched_ref) # Maps ref -> tgt
        rot, tran = si.rotran
        transformed_point = np.dot(point, rot) + tran
        
        # --- Verification Logic ---
        logger.info(f"Alignment successful. RMSD: {si.rms:.3f} across {len(matched_ref)} residues.")
        if si.rms < 1.0:
            logger.info("  (Note: RMSD < 1.0A indicates high-quality structural identity)")
        
        # Calculate Identity
        identity = (len(matched_ref) / max(len(ref_seq), len(tgt_seq))) * 100
        logger.info(f"  Sequence Identity: {identity:.1f}%")

        # Save aligned structure for user to verify in PyMOL
        try:
            # We need to apply transformation to all atoms in ref_structure
            ref_structure.transform(rot, tran)
            
            verify_path = Path("results/ui_inference/temp_proc/aligned_verification.pdb")
            verify_path.parent.mkdir(parents=True, exist_ok=True)
            
            io = PDBIO()
            io.set_structure(ref_structure)
            io.save(str(verify_path))
            logger.info(f"  Saved aligned reference to: {verify_path}")
            logger.info("  You can open this file and your target PDB in PyMOL to verify the overlap.")
        except Exception as e_save:
            logger.warning(f"  Could not save verification PDB: {e_save}")
        # ---------------------------
        
        return transformed_point
    except Exception as e:
        logger.warning(f"Superimposition computation failed: {e}")
        return point

def get_interface_center_from_complex(complex_path, target_structure=None):
    """
    Find the geometric center of the protein interface in a protein-DNA complex.
    If target_structure is provided, the center is mapped to its coordinate space.
    """
    parser = MMCIFParser(QUIET=True)
    try:
        structure = parser.get_structure('complex', str(complex_path))
    except:
        # Try PDB parser if CIF fails
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure('complex', str(complex_path))
        
    dna_atoms = []
    protein_atoms = []
    dna_resnames = {'DA', 'DT', 'DC', 'DG', 'DI', 'A', 'T', 'C', 'G', 'U'}
    
    for model in structure:
        for chain in model:
            for residue in chain:
                resname = residue.get_resname().strip().upper()
                if resname in dna_resnames or (len(resname) == 2 and resname[0] == 'D'):
                    for atom in residue: dna_atoms.append(atom)
                else:
                    for atom in residue: protein_atoms.append(atom)
    
    if not dna_atoms:
        logger.warning("No DNA found in interface complex!")
        return None
        
    # Find protein atoms close to DNA
    ns = NeighborSearch(protein_atoms)
    interface_atoms = []
    
    # Check neighbors for a sample of DNA atoms to save time
    sample_dna = dna_atoms[::5] # Every 5th atom
    for d_atom in sample_dna:
        neighbors = ns.search(d_atom.get_coord(), 10.0, level='A')
        interface_atoms.extend(neighbors)
        
    if not interface_atoms:
        logger.warning("No interface atoms found (<10A from DNA).")
        return None
        
    coords = np.array([a.get_coord() for a in interface_atoms])
    center = coords.mean(axis=0)
    
    # Optional: Structural Alignment
    if target_structure is not None:
        center = align_and_transform_point(structure, target_structure, center)
        
    return center

def convert_cif_to_pdb(cif_path, output_pdb_path):
    """Convert CIF to PDB using BioPython."""
    try:
        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure("converted", str(cif_path))
        
        # Verify atom count
        atoms = list(structure.get_atoms())
        if not atoms:
            logger.error(f"CIF parsed but no atoms found in {cif_path}")
            return False
            
        io = PDBIO()
        io.set_structure(structure)
        io.save(str(output_pdb_path))
        logger.info(f"Converted CIF to PDB: {output_pdb_path.name} ({len(atoms)} atoms)")
        return True
    except Exception as e:
        logger.error(f"CIF conversion failed: {e}")
        return False

def extract_protein_from_complex(complex_path, output_pdb_path):
    """
    Extract only amino acid residues from a complex (Protein-DNA/Ligand) and save as PDB.
    This ensures the protein used for design is in the exact same coordinate space and 
    conformation as the reference interface.
    """
    logger.info(f"Extracting protein residues from complex: {complex_path}")
    parser = MMCIFParser(QUIET=True)
    try:
        structure = parser.get_structure('complex', str(complex_path))
    except:
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure('complex', str(complex_path))
        
    class AminoAcidSelect(Select):
        def accept_residue(self, residue):
            resname = residue.get_resname().strip().upper()
            # Standard nucleic acids
            dna_resnames = {'DA', 'DT', 'DC', 'DG', 'DI', 'A', 'T', 'C', 'G', 'U'}
            if resname in dna_resnames or (len(resname) == 2 and resname[0] == 'D'):
                return 0
            # Common water/ions (Clean script will handle more, but we filter obvious DNA here)
            if resname in ['HOH', 'WAT', 'TIP3']:
                return 0
            return 1

    io = PDBIO()
    io.set_structure(structure)
    io.save(str(output_pdb_path), AminoAcidSelect())
    
    # Verify extraction
    try:
        p = PDBParser(QUIET=True)
        s = p.get_structure('check', str(output_pdb_path))
        n_atoms = len(list(s.get_atoms()))
        if n_atoms > 0:
            logger.info(f"Successfully extracted protein with {n_atoms} atoms.")
            return True
    except:
        pass
    return False

def run_full_preprocessing(input_pdb, output_dir, apbs_exe, interface_complex=None):
    """Run Clean -> Minimize -> Patch -> Features -> ESM2 -> Integrate."""
    proc_dir = Path(output_dir) / "temp_proc"
    proc_dir.mkdir(parents=True, exist_ok=True)
    
    logger.info(f"Preprocessing target: {input_pdb.name}")
    
    # 0. Convert CIF to PDB if needed
    if input_pdb.suffix.lower() == '.cif':
        converted_pdb = proc_dir / f"{input_pdb.stem}.pdb"
        if not converted_pdb.exists():
            if not convert_cif_to_pdb(input_pdb, converted_pdb):
                raise RuntimeError("Failed to convert input CIF to PDB.")
        input_pdb = converted_pdb
    
    # 1. Clean
    cleaned_pdb = proc_dir / "cleaned.pdb"
    if not mod_clean.clean_pdb(input_pdb, cleaned_pdb):
        logger.warning("Cleaning failed, using original PDB.")
        shutil.copy(input_pdb, cleaned_pdb)
    
    # 2. Minimize
    minimized_pdb = proc_dir / "minimized.pdb"
    if not mod_min.minimize_pdb(cleaned_pdb, minimized_pdb):
        logger.warning("Minimization failed, using cleaned PDB.")
        shutil.copy(cleaned_pdb, minimized_pdb)
        
    # 3. Patch Extraction (15A Whole Residue)
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('protein', str(minimized_pdb))
    
    centers = []
    
    # A. Use Interface Complex if provided
    if interface_complex:
        logger.info(f"Using interface definition from: {interface_complex}")
        center = get_interface_center_from_complex(interface_complex, target_structure=structure)
        if center is not None:
            centers = [center]
            logger.info(f"Calculated interface center: {center}")
    
    # B. If no interface provided or failed, try Docker fpocket
    if not centers:
        fp_out = run_fpocket(minimized_pdb)
        centers = get_pocket_centers(fp_out) if fp_out else []
    
    # C. Fallback to geometric detector
    if not centers:
        logger.info("Using geometric detector...")
        centers = detect_pockets_python(structure, num_pockets=3)
        
    patch_dir = proc_dir / "patches"
    patch_dir.mkdir(exist_ok=True)
    
    # Try to extract patches
    patches = extract_residues_around_points(structure, centers, "target", patch_dir, radius=15.0)
    
    # D. ULTIMATE FALLBACK: If extraction fails, use protein from complex directly
    if not patches and interface_complex:
        logger.warning("Failed to map binding site to target protein. Switching to protein extracted from complex.")
        alt_protein_pdb = proc_dir / "protein_from_complex.pdb"
        if extract_protein_from_complex(interface_complex, alt_protein_pdb):
            # Re-run preprocessing with the extracted protein
            # Note: We recurse once but without the interface_complex mapping to avoid infinite loop
            # and we use the center directly from the complex since it's now the same space.
            logger.info("Re-running preprocessing with extracted protein...")
            
            # Re-calculate center without alignment (since it's the same structure)
            new_center = get_interface_center_from_complex(interface_complex, target_structure=None)
            
            # Clean and minimize the extracted protein
            alt_cleaned = proc_dir / "alt_cleaned.pdb"
            mod_clean.clean_pdb(alt_protein_pdb, alt_cleaned)
            alt_min = proc_dir / "alt_minimized.pdb"
            mod_min.minimize_pdb(alt_cleaned, alt_min)
            
            alt_structure = parser.get_structure('alt_protein', str(alt_min))
            patches = extract_residues_around_points(alt_structure, [new_center], "target", patch_dir, radius=15.0)
            
            # If successful, update the main structure variable for subsequent steps (ESM2, etc.)
            if patches:
                structure = alt_structure
                minimized_pdb = alt_min
                logger.info("Successfully switched to extracted protein.")

    if not patches:
        # Final desperate attempt: center of mass
        logger.warning("All pocket detection failed. Using center of mass.")
        coords = np.array([a.get_coord() for a in structure.get_atoms()])
        centers = [coords.mean(axis=0)]
        patches = extract_residues_around_points(structure, centers, "target", patch_dir, radius=15.0)

    if not patches:
        raise RuntimeError("Failed to extract any binding patches from protein.")
        
    # We take the best patch (index 0)
    target_patch = patches[0]
    logger.info(f"Selected target patch: {target_patch.name}")
    
    # 4. Extract Physical Features
    feature_dir = proc_dir / "features"
    feature_dir.mkdir(exist_ok=True)
    
    # Create subdirectories required by 04_extract_features
    (feature_dir / "graphs").mkdir(exist_ok=True)
    inter_dir = feature_dir / "intermediate"
    inter_dir.mkdir(exist_ok=True)
    for sub in ['pqr', 'electric', 'hydro', 'sasa', 'pocket', 'hbond']:
        (inter_dir / sub).mkdir(exist_ok=True)
    
    # 04 script's process_single_file expects (f, output_dir, apbs_exe)
    res = mod_feat.process_single_file((target_patch, feature_dir, apbs_exe))
    if res is not None:
        raise RuntimeError(f"Feature extraction failed: {res}")
    
    # 5. ESM-2
    esm_dir = proc_dir / "esm2"
    esm_dir.mkdir(exist_ok=True)
    model_esm, alphabet, batch_converter = mod_esm.load_esm2_model()
    
    mod_esm.process_single_file(minimized_pdb, esm_dir, model_esm, batch_converter, 'cuda', 30, 256, target_id="target")
    
    # 6. Integrate
    final_dir = proc_dir / "final"
    final_dir.mkdir(exist_ok=True)
    
    graph_stem = target_patch.stem 
    graph_pt = feature_dir / "graphs" / f"{graph_stem}.pt"
    
    if not graph_pt.exists():
        raise FileNotFoundError(f"Graph file not found: {graph_pt}")

    res = mod_int.process_single((graph_pt, patch_dir, input_pdb.parent, esm_dir, final_dir, input_pdb.parent, proc_dir))
    if str(res).startswith('error'):
        raise RuntimeError(f"Integration failed: {res}")
        
    final_pt = final_dir / f"{graph_stem}.pt"
    return final_pt

# ============================================================================
# Inference Logic
# ============================================================================

def decode_sequence(tokens, dna_only=True):
    """
    Decode token sequence to DNA string.
    Only includes valid nucleic acid tokens (A, C, G, T, U, N).
    Excludes special tokens: <pad>, <sos>, <eos>, <unk>
    """
    seq = []
    valid_nucleic_ids = {4, 5, 6, 7, 8, 9}  # A, C, G, T, U, N from NUCLEIC_ACID_VOCAB
    eos_id = NUCLEIC_ACID_VOCAB['<eos>']
    
    for t in tokens:
        t_id = t.item()
        if t_id == eos_id:
            break
        if t_id in valid_nucleic_ids and t_id in ID_TO_NUCLEIC:
            base = ID_TO_NUCLEIC[t_id]
            if dna_only and base == 'U':
                base = 'T'
            seq.append(base)
    return "".join(seq)

@torch.no_grad()
def design(args):
    logger.info(f">>> Processing {args.protein_file}")
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # 1. Preprocess Target Protein
    # Get APBS path from environment variable or use default
    apbs_path = os.getenv('APBS_PATH')
    if not apbs_path:
        # Platform-specific defaults
        if sys.platform == 'win32':
            apbs_path = os.path.abspath(r"APBS-3.0.0_Windows\bin\apbs.exe")
        elif sys.platform == 'linux':
            apbs_path = os.path.abspath("APBS-3.0.0_Linux/bin/apbs")
        elif sys.platform == 'darwin':
            apbs_path = os.path.abspath("APBS-3.0.0_MacOS/bin/apbs")
        else:
            apbs_path = "apbs"  # Assume in PATH
    
    if not os.path.exists(apbs_path):
        raise FileNotFoundError(
            f"APBS executable not found at {apbs_path}. "
            f"Please set APBS_PATH environment variable or ensure APBS is installed."
        )
    
    logger.info(f"Using APBS at: {apbs_path}")
    try:
        protein_pt = run_full_preprocessing(Path(args.protein_file), output_dir, apbs_path, args.interface_complex)
    except (RuntimeError, FileNotFoundError, ValueError) as e:
        logger.error(f"Preprocessing failed: {e}")
        import traceback
        traceback.print_exc()
        return
    except Exception as e:
        logger.error(f"Unexpected error during preprocessing: {e}")
        import traceback
        traceback.print_exc()
        return

    # 2. Load Model
    logger.info("Loading Model...")
    config = FinetuneConfig()
    model = AptaGen3DFinetune(config).to(device)
    try:
        ckpt = torch.load(args.checkpoint, map_location=device, weights_only=False)
        state_dict = ckpt['model_state_dict'] if 'model_state_dict' in ckpt else ckpt
        model.load_state_dict(state_dict, strict=False)
        model.eval()
        logger.info("Model loaded successfully")
    except FileNotFoundError as e:
        logger.error(f"Checkpoint file not found: {e}")
        return
    except (KeyError, RuntimeError) as e:
        logger.error(f"Failed to load checkpoint (state dict mismatch): {e}")
        logger.info("Attempting to load with strict=False...")
        try:
            model.load_state_dict(state_dict, strict=False)
            model.eval()
            logger.warning("Model loaded with strict=False (some weights may not match)")
        except Exception as e2:
            logger.error(f"Failed to load checkpoint even with strict=False: {e2}")
            return
    except Exception as e:
        logger.error(f"Unexpected error loading checkpoint: {e}")
        import traceback
        traceback.print_exc()
        return
    
    # 3. Load Target Graph
    graph = torch.load(protein_pt)
    x = graph['x'].to(device)
    pos = graph['pos'].to(device)
    # GEOMETRIC NORMALIZATION
    pos = pos - pos.mean(dim=0, keepdim=True)
    
    edge_index = graph.get('edge_index')
    if edge_index is None:
        dist = torch.cdist(pos, pos)
        # Exclude self-loops (dist == 0) and only keep edges within 10Å
        mask = (dist < 10.0) & (dist > 0)
        edge_index = torch.nonzero(mask, as_tuple=False).t()
    edge_index = edge_index.to(device)
    
    # 4. Generation Loop
    logger.info(f"Generating {args.num_samples} Candidates...")
    
    # Determine lengths
    if args.sweep_mode:
        # +1 because SOS token is generated first but skipped in decoding
        lengths = [L + 1 for L in range(args.min_len, args.max_len + 1, 1)]
        samples_per_len = args.num_samples
        logger.info(f"Sweep mode enabled: generating sequences with lengths {lengths}")
        logger.info(f"  Total length range: {args.min_len} to {args.max_len} (step=1)")
        logger.info(f"  Samples per length: {samples_per_len}")
    else:
        target_len = args.fixed_len if args.fixed_len else 40
        # +1 because SOS token is generated first but skipped in decoding
        fixed_length = target_len + 1
        lengths = [fixed_length]
        samples_per_len = args.num_samples
        logger.info(f"Fixed length mode: generating {args.num_samples} sequences of target length {target_len}")

    candidates = []
    
    # Get Target Protein Embedding
    prot_repr, mask_repr = model.protein_encoder(x, edge_index, torch.zeros(x.size(0), dtype=torch.long, device=device))
    vec_pos = F.normalize((prot_repr * mask_repr.unsqueeze(-1)).sum(dim=1) / mask_repr.sum(dim=1, keepdim=True), p=2, dim=1)

    # Flatten tasks for progress tracking
    tasks = [(L, i) for L in lengths for i in range(samples_per_len)]
    total_steps = len(tasks)
    
    logger.info(f"Starting generation of {total_steps} candidates...")
    
    for step_idx, (L, _) in enumerate(tqdm(tasks, desc="Generating")):
        # Notify UI
        print(f"__PROGRESS__{step_idx+1}/{total_steps}", flush=True)
        
        # Generate
        batch_idx = torch.zeros(x.size(0), dtype=torch.long, device=device)
        try:
            tokens = model.generate(
                x, edge_index, batch_idx,
                max_len=L, temperature=args.temperature, top_p=args.top_p, force_full_length=args.force_full_length
            )
            
            seq_str = decode_sequence(tokens[0], dna_only=True)
            if not seq_str:
                continue

            # Enforce length constraints
            if args.sweep_mode:
                if len(seq_str) < args.min_len or len(seq_str) > args.max_len:
                    continue
            else:
                target_len = args.fixed_len if args.fixed_len else 40
                if len(seq_str) != target_len:
                    continue
            
            # Re-score
            input_tokens = tokens[:, :-1]
            logits, _, embedding = model(
                x, edge_index, batch_idx,
                input_tokens, return_embedding=True
            )
            
            # Kd prediction from the same pair-conditioned representation used in finetuning.
            pair_repr = model.pool_pair_embedding(embedding, input_tokens)
            pred_kd_log = model.affinity_head(pair_repr).item()
            
            # Specificity
            vec_anchor = F.normalize(embedding.mean(dim=1), p=2, dim=1)
            spec_dist = torch.norm(vec_anchor - vec_pos, p=2).item()
            
            candidates.append({
                'sequence': seq_str,
                'length': len(seq_str),
                'pred_kd_nm': 10 ** pred_kd_log,
                'specificity_dist': spec_dist,
                'rank_score': pred_kd_log + spec_dist 
            })
        except Exception as e:
            logger.warning(f"Generation failed for 1 sample: {e}")
            continue

    # 5. Export Results
    if candidates:
        df = pd.DataFrame(candidates).sort_values('rank_score')
        df = df.drop_duplicates('sequence')
        
        output_file = output_dir / f"designed_aptamers_{Path(args.protein_file).stem}.csv"
        df.to_csv(output_file, index=False)
        
        logger.info(f"=== Design Complete ===")
        logger.info(f"Top 3 Candidates for {Path(args.protein_file).stem}:")
        for i in range(min(3, len(df))):
            c = df.iloc[i]
            logger.info(f"  {i+1}. {c['sequence']} (Kd: {c['pred_kd_nm']:.2f} nM, Spec: {c['specificity_dist']:.3f})")
        logger.info(f"Results saved to {output_file}")
    else:
        logger.error("No candidates generated.")

def main():
    parser = argparse.ArgumentParser(description="AptaGen-3D Design Engine")
    parser.add_argument('--protein_file', required=True, help="Target protein PDB/CIF")
    parser.add_argument('--interface_complex', help="Optional: Reference complex (CIF) to define the binding site")
    parser.add_argument('--checkpoint', required=True, help="Model checkpoint")
    parser.add_argument('--num_samples', type=int, default=50, 
                        help='Total number of candidate sequences to generate')
    parser.add_argument('--temperature', type=float, default=1.0,
                        help='Sampling temperature (higher = more diverse)')
    parser.add_argument('--top_p', type=float, default=0.9,
                        help='Nucleus sampling threshold (0-1)')
    parser.add_argument('--fixed_len', type=int, default=None,
                        help='Fixed sequence length (ignored if sweep_mode is enabled)')
    parser.add_argument('--min_len', type=int, default=20,
                        help='Minimum sequence length for sweep_mode')
    parser.add_argument('--max_len', type=int, default=60,
                        help='Maximum sequence length for sweep_mode')
    parser.add_argument('--sweep_mode', action='store_true',
                        help='Enable length sweep: generate sequences from min_len to max_len (step=1) and compare all')
    parser.add_argument('--force_full_length', action='store_true',
                        help='Force sequences to reach max_len (disable early stopping)')
    parser.add_argument('--output_dir', default='results/design_v2',
                        help='Output directory for results')
    
    args = parser.parse_args()
    
    # Parameter validation
    if args.min_len > args.max_len:
        raise ValueError(f"min_len ({args.min_len}) must be <= max_len ({args.max_len})")
    
    if args.min_len < 1:
        raise ValueError(f"min_len ({args.min_len}) must be >= 1")
    
    if args.max_len < args.min_len:
        raise ValueError(f"max_len ({args.max_len}) must be >= min_len ({args.min_len})")
    
    if args.num_samples < 1:
        raise ValueError(f"num_samples ({args.num_samples}) must be >= 1")
    
    if args.temperature <= 0:
        raise ValueError(f"temperature ({args.temperature}) must be > 0")
    
    if not (0 < args.top_p <= 1.0):
        raise ValueError(f"top_p ({args.top_p}) must be in range (0, 1]")
    
    if args.fixed_len is not None and args.fixed_len < 1:
        raise ValueError(f"fixed_len ({args.fixed_len}) must be >= 1")
    
    # Check input files exist
    if not os.path.exists(args.protein_file):
        raise FileNotFoundError(f"Protein file not found: {args.protein_file}")
    
    if not os.path.exists(args.checkpoint):
        raise FileNotFoundError(f"Checkpoint file not found: {args.checkpoint}")
    
    if args.interface_complex and not os.path.exists(args.interface_complex):
        raise FileNotFoundError(f"Interface complex file not found: {args.interface_complex}")
    
    design(args)

if __name__ == '__main__':
    main()
