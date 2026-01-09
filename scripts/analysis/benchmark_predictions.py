#!/usr/bin/env python
"""
benchmark_predictions.py - Aptamer Binding Site Analysis

This script analyzes AlphaFold3-predicted protein-aptamer complexes to:
1. Determine which binding site (Exosite 1 or Exosite 2) the aptamer targets
2. Estimate binding affinity via H-bond count and VdW contacts
3. Compare predicted binding with reference structures

Usage:
    python scripts/analysis/benchmark_predictions.py

The script is preconfigured for Thrombin-aptamer analysis (TBA/HD22).
"""

import os
import sys
import warnings
import argparse
from pathlib import Path
from typing import Dict, List, Set, Tuple, Optional
from dataclasses import dataclass

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser, PDBParser, Superimposer
from Bio.PDB.Polypeptide import is_aa

warnings.simplefilter('ignore')

# ============================================================================
# Thrombin Exosite Definitions (Chymotrypsinogen Numbering)
# ============================================================================

# Exosite 1 (Fibrinogen/TBA Binding Site)
# Key residues: Arg67-Ile82 loop, especially R75, Y76, R77A, I79, H71, K70
EXOSITE_1_RESIDUES = set(range(67, 83))  # Residues 67-82

# Exosite 2 (Heparin/HD22 Binding Site)  
# Key residues: R93, R101, R233, K236, K240
EXOSITE_2_RESIDUES = {89, 90, 91, 92, 93, 94, 95, 96, 97, 98, 99, 100, 101, 102,
                      229, 230, 231, 232, 233, 234, 235, 236, 237, 238, 239, 240}

# Van der Waals radii (Å) for common elements
VDW_RADII = {
    'H': 1.20, 'C': 1.70, 'N': 1.55, 'O': 1.52,
    'S': 1.80, 'P': 1.80, 'F': 1.47, 'CL': 1.75,
    'BR': 1.85, 'I': 1.98, 'FE': 1.94, 'ZN': 1.39,
    'MG': 1.73, 'CA': 2.31, 'NA': 2.27, 'K': 2.75
}

# ============================================================================
# Data Classes
# ============================================================================

@dataclass
class BindingAnalysis:
    """Results of binding site analysis."""
    name: str
    exosite1_contacts: int
    exosite2_contacts: int
    primary_site: str  # "Exosite1", "Exosite2", "Both", "Neither"
    h_bonds: int
    strong_h_bonds: int  # <3.0 Å
    vdw_contacts: int
    close_contacts: int  # <4.0 Å
    interface_residues: Set[Tuple]
    buried_surface_area: float
    affinity_score: float  # Composite score


# ============================================================================
# Structure Analysis Functions
# ============================================================================

def parse_structure(filepath: str):
    """Parse CIF or PDB structure file."""
    path = Path(filepath)
    if path.suffix.lower() == '.cif':
        parser = MMCIFParser(QUIET=True)
    else:
        parser = PDBParser(QUIET=True)
    return parser.get_structure(path.stem, str(path))


def get_chain_atoms(structure, chain_type: str) -> Tuple[List, List]:
    """
    Get atoms from protein or DNA chains.
    Returns: (atoms_list, chains_list)
    """
    atoms, chains = [], []
    model = structure[0]
    
    for chain in model:
        residues = list(chain)
        if not residues:
            continue
        
        aa_count = sum(1 for r in residues if is_aa(r, standard=True))
        is_protein = len(residues) > 0 and (aa_count / len(residues)) > 0.8
        
        if chain_type == 'protein' and is_protein:
            for res in residues:
                for atom in res:
                    atoms.append(atom)
            chains.append(chain)
            
        elif chain_type == 'dna' and not is_protein:
            for res in residues:
                for atom in res:
                    atoms.append(atom)
            chains.append(chain)
    
    return atoms, chains


def calculate_distance(coord1: np.ndarray, coord2: np.ndarray) -> float:
    """Calculate Euclidean distance between two coordinates."""
    return np.sqrt(np.sum((coord1 - coord2) ** 2))


def is_hydrogen_bond(donor_atom, acceptor_atom, dist: float) -> Tuple[bool, bool]:
    """
    Check if two atoms form a hydrogen bond.
    Returns: (is_hbond, is_strong_hbond)
    
    Criteria:
    - Distance < 3.5 Å (< 3.0 Å for strong)
    - Donor/Acceptor atoms: N, O
    """
    if dist > 3.5:
        return False, False
    
    d_elem = donor_atom.element.upper() if hasattr(donor_atom, 'element') else 'X'
    a_elem = acceptor_atom.element.upper() if hasattr(acceptor_atom, 'element') else 'X'
    
    if d_elem in ['N', 'O'] and a_elem in ['N', 'O']:
        return True, dist < 3.0
    
    return False, False


def is_vdw_contact(atom1, atom2, dist: float) -> bool:
    """
    Check if two atoms are in VdW contact.
    Contact = distance < sum of VdW radii + 0.5 Å
    """
    elem1 = atom1.element.upper() if hasattr(atom1, 'element') else 'C'
    elem2 = atom2.element.upper() if hasattr(atom2, 'element') else 'C'
    
    r1 = VDW_RADII.get(elem1, 1.70)
    r2 = VDW_RADII.get(elem2, 1.70)
    
    return dist < (r1 + r2 + 0.5)


def get_residue_number(residue) -> int:
    """Extract residue number from residue object."""
    return residue.id[1]


def analyze_binding_site(structure, name: str) -> BindingAnalysis:
    """
    Comprehensive binding site analysis.
    """
    protein_atoms, _ = get_chain_atoms(structure, 'protein')
    dna_atoms, _ = get_chain_atoms(structure, 'dna')
    
    if not protein_atoms or not dna_atoms:
        return BindingAnalysis(
            name=name,
            exosite1_contacts=0,
            exosite2_contacts=0,
            primary_site="No DNA Found",
            h_bonds=0,
            strong_h_bonds=0,
            vdw_contacts=0,
            close_contacts=0,
            interface_residues=set(),
            buried_surface_area=0.0,
            affinity_score=0.0
        )
    
    # Initialize counters
    exosite1_contacts = 0
    exosite2_contacts = 0
    h_bonds = 0
    strong_h_bonds = 0
    vdw_contacts = 0
    close_contacts = 0
    interface_residues = set()
    
    # Pre-compute DNA coordinates for efficiency
    dna_coords = np.array([a.get_coord() for a in dna_atoms])
    
    # Analyze each protein atom
    for p_atom in protein_atoms:
        p_coord = p_atom.get_coord()
        p_res = p_atom.get_parent()
        res_num = get_residue_number(p_res)
        
        # Calculate distances to all DNA atoms
        for j, d_atom in enumerate(dna_atoms):
            d_coord = dna_coords[j]
            dist = calculate_distance(p_coord, d_coord)
            
            if dist > 6.0:  # Skip distant atoms
                continue
            
            # Close contact
            if dist < 4.0:
                close_contacts += 1
                interface_residues.add((p_res.get_parent().id, p_res.id))
                
                # Check Exosite involvement
                if res_num in EXOSITE_1_RESIDUES:
                    exosite1_contacts += 1
                if res_num in EXOSITE_2_RESIDUES:
                    exosite2_contacts += 1
            
            # Hydrogen bond
            is_hb, is_strong = is_hydrogen_bond(p_atom, d_atom, dist)
            if is_hb:
                h_bonds += 1
                if is_strong:
                    strong_h_bonds += 1
            
            # VdW contact
            if is_vdw_contact(p_atom, d_atom, dist):
                vdw_contacts += 1
    
    # Determine primary binding site
    if exosite1_contacts > exosite2_contacts * 2:
        primary_site = "Exosite1 (TBA-like)"
    elif exosite2_contacts > exosite1_contacts * 2:
        primary_site = "Exosite2 (HD22-like)"
    elif exosite1_contacts > 10 and exosite2_contacts > 10:
        primary_site = "Both"
    elif exosite1_contacts > 5 or exosite2_contacts > 5:
        primary_site = f"Exosite{'1' if exosite1_contacts > exosite2_contacts else '2'} (weak)"
    else:
        primary_site = "Neither (alternative site)"
    
    # Estimate buried surface area (simplified)
    buried_area = len(interface_residues) * 150.0  # ~150 Å² per residue
    
    # Composite affinity score (higher = better)
    # Weighted: H-bonds (most important), close contacts, VdW
    affinity_score = (
        strong_h_bonds * 3.0 +
        h_bonds * 1.5 +
        close_contacts * 0.3 +
        vdw_contacts * 0.1
    )
    
    return BindingAnalysis(
        name=name,
        exosite1_contacts=exosite1_contacts,
        exosite2_contacts=exosite2_contacts,
        primary_site=primary_site,
        h_bonds=h_bonds,
        strong_h_bonds=strong_h_bonds,
        vdw_contacts=vdw_contacts,
        close_contacts=close_contacts,
        interface_residues=interface_residues,
        buried_surface_area=buried_area,
        affinity_score=affinity_score
    )


def calculate_interface_iou(ref_interface: Set, pred_interface: Set) -> float:
    """Calculate Intersection over Union of interface residues."""
    if not ref_interface and not pred_interface:
        return 1.0
    union = len(ref_interface.union(pred_interface))
    intersection = len(ref_interface.intersection(pred_interface))
    return intersection / union if union > 0 else 0.0


def align_and_calculate_rmsd(ref_struct, pred_struct) -> float:
    """Align structures on protein CA atoms and return DNA RMSD."""
    try:
        ref_prot = [a for a in ref_struct.get_atoms() 
                    if a.name == 'CA' and is_aa(a.get_parent(), standard=True)]
        pred_prot = [a for a in pred_struct.get_atoms() 
                     if a.name == 'CA' and is_aa(a.get_parent(), standard=True)]
        
        if abs(len(ref_prot) - len(pred_prot)) > 50:
            return -1.0
        
        l = min(len(ref_prot), len(pred_prot))
        if l == 0:
            return -1.0
        
        # Superimpose
        si = Superimposer()
        si.set_atoms(ref_prot[:l], pred_prot[:l])
        si.apply(pred_struct.get_atoms())
        
        # Calculate DNA RMSD
        ref_dna = [a for a in ref_struct.get_atoms() 
                   if not is_aa(a.get_parent(), standard=True) and a.name in ["C4'", "P"]]
        pred_dna = [a for a in pred_struct.get_atoms() 
                    if not is_aa(a.get_parent(), standard=True) and a.name in ["C4'", "P"]]
        
        if not ref_dna or not pred_dna:
            return -1.0
        
        l = min(len(ref_dna), len(pred_dna))
        ref_coords = np.array([a.get_coord() for a in ref_dna[:l]])
        pred_coords = np.array([a.get_coord() for a in pred_dna[:l]])
        
        diff = ref_coords - pred_coords
        rmsd = np.sqrt((diff * diff).sum() / l)
        return rmsd
        
    except Exception as e:
        print(f"RMSD calculation error: {e}")
        return -1.0


# ============================================================================
# Benchmark Functions
# ============================================================================

def benchmark_aptamers(reference_file: str, prediction_files: List[str], 
                       target_name: str = "Target") -> pd.DataFrame:
    """
    Benchmark predicted aptamer complexes against reference.
    """
    print(f"\n{'='*70}")
    print(f"APTAMER BINDING SITE ANALYSIS: {target_name}")
    print(f"{'='*70}")
    print(f"Reference: {os.path.basename(reference_file)}")
    print(f"Predictions: {len(prediction_files)} files")
    
    # Analyze reference
    ref_struct = parse_structure(reference_file)
    ref_analysis = analyze_binding_site(ref_struct, "Reference")
    
    print(f"\n--- Reference Structure ---")
    print(f"  Primary Site: {ref_analysis.primary_site}")
    print(f"  H-Bonds: {ref_analysis.h_bonds} (Strong: {ref_analysis.strong_h_bonds})")
    print(f"  Close Contacts: {ref_analysis.close_contacts}")
    print(f"  Exosite1 Contacts: {ref_analysis.exosite1_contacts}")
    print(f"  Exosite2 Contacts: {ref_analysis.exosite2_contacts}")
    
    results = []
    
    for pred_file in prediction_files:
        if not os.path.exists(pred_file):
            print(f"  Warning: File not found: {pred_file}")
            continue
        
        pred_name = Path(pred_file).parent.name
        
        try:
            pred_struct = parse_structure(pred_file)
            pred_analysis = analyze_binding_site(pred_struct, pred_name)
            
            # Calculate comparison metrics
            rmsd = align_and_calculate_rmsd(ref_struct, pred_struct)
            iou = calculate_interface_iou(ref_analysis.interface_residues, 
                                          pred_analysis.interface_residues)
            
            # Site match
            ref_primary = "Exosite1" if "Exosite1" in ref_analysis.primary_site else "Exosite2"
            pred_primary = "Exosite1" if "Exosite1" in pred_analysis.primary_site else "Exosite2"
            site_match = "✓ Yes" if ref_primary == pred_primary else "✗ No"
            
            # Affinity comparison
            affinity_ratio = pred_analysis.affinity_score / max(ref_analysis.affinity_score, 1.0)
            affinity_class = "Strong" if affinity_ratio > 0.8 else "Moderate" if affinity_ratio > 0.5 else "Weak"
            
            results.append({
                "Structure": pred_name,
                "Binding_Site": pred_analysis.primary_site,
                "Site_Match": site_match,
                "H_Bonds": pred_analysis.h_bonds,
                "Strong_HB": pred_analysis.strong_h_bonds,
                "VdW_Contacts": pred_analysis.vdw_contacts,
                "Close_Contacts": pred_analysis.close_contacts,
                "Exosite1": pred_analysis.exosite1_contacts,
                "Exosite2": pred_analysis.exosite2_contacts,
                "IoU": round(iou, 3),
                "DNA_RMSD": round(rmsd, 2) if rmsd > 0 else "N/A",
                "Affinity_Score": round(pred_analysis.affinity_score, 1),
                "Affinity_Class": affinity_class
            })
            
        except Exception as e:
            print(f"  Error processing {pred_name}: {e}")
    
    df = pd.DataFrame(results)
    
    print(f"\n--- Prediction Results ---")
    if not df.empty:
        display_cols = ["Structure", "Binding_Site", "Site_Match", "H_Bonds", 
                        "Strong_HB", "Affinity_Score", "Affinity_Class"]
        print(df[display_cols].to_string(index=False))
    
    return df


def main():
    """Main analysis pipeline for TBA and HD22 aptamers."""
    
    # ==================== TBA Analysis (Exosite 1) ====================
    print("\n" + "="*70)
    print("THROMBIN BINDING APTAMER (TBA) ANALYSIS - Exosite 1")
    print("="*70)
    
    tba_ref = r"test\TBA\fold_tba_ans\fold_tba_ans_model_0.cif"
    tba_preds = [
        r"test\TBA\tba_1\fold_tba_1_model_0.cif",
        r"test\TBA\tba_2\fold_tba_2_model_0.cif",
        r"test\TBA\tba_3\fold_tba_3_model_0.cif",
    ]
    
    if os.path.exists(tba_ref):
        tba_df = benchmark_aptamers(tba_ref, tba_preds, "TBA (Exosite 1)")
        tba_df.to_csv("benchmark_tba_results.csv", index=False)
        print(f"\nSaved: benchmark_tba_results.csv")
    else:
        print(f"Reference not found: {tba_ref}")
    
    # ==================== HD22 Analysis (Exosite 2) ====================
    print("\n" + "="*70)
    print("HD22 APTAMER ANALYSIS - Exosite 2")
    print("="*70)
    
    hd22_ref = r"test\HD22\fold_hd22_ans\fold_hd22_ans_model_0.cif"
    hd22_preds = [
        r"test\HD22\hd22_1\fold_hd22_1_model_0.cif",
        r"test\HD22\hd22_2\fold_hd22_2_model_0.cif",
        r"test\HD22\hd22_3\fold_hd22_3_model_0.cif",
    ]
    
    if os.path.exists(hd22_ref):
        hd22_df = benchmark_aptamers(hd22_ref, hd22_preds, "HD22 (Exosite 2)")
        hd22_df.to_csv("benchmark_hd22_results.csv", index=False)
        print(f"\nSaved: benchmark_hd22_results.csv")
    else:
        print(f"Reference not found: {hd22_ref}")
    
    # ==================== Summary ====================
    print("\n" + "="*70)
    print("ANALYSIS COMPLETE")
    print("="*70)
    print("""
Interpretation Guide:
  - Site_Match: Does the predicted aptamer bind the same exosite as reference?
  - H_Bonds: Total hydrogen bonds (major contributor to affinity)
  - Strong_HB: H-bonds <3.0 Å (strongest interactions)
  - Affinity_Score: Composite score (higher = better predicted affinity)
  - Affinity_Class: Strong (>80% of ref), Moderate (50-80%), Weak (<50%)
  
Key Criteria for Good Aptamer:
  1. Correct binding site (Site_Match = Yes)
  2. High H-bond count (comparable to reference)
  3. High affinity score
  4. Low DNA RMSD if comparing similar sequences
    """)


if __name__ == "__main__":
    main()
