import os
import json
import glob
import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from tqdm import tqdm
from pathlib import Path

def get_interactions(structure, dist_cutoff=4.5, hbond_cutoff=3.5):
    """
    Analyze interactions between Protein and DNA chains.
    Returns:
        interface_residues: Set of protein residues (id) in contact
        num_contacts: Total atomic contacts < dist_cutoff
        num_hbonds: Potential hydrogen bonds < hbond_cutoff (simple dist check between N/O)
    """
    model = structure[0]
    atoms = list(model.get_atoms())
    
    protein_atoms = []
    dna_atoms = []
    
    # Heuristic chain identification
    # AF3 usually puts protein first? Or we check residue names.
    for atom in atoms:
        res = atom.get_parent()
        resname = res.get_resname().strip().upper()
        
        # Check standard AA
        if is_aa(res, standard=True):
            protein_atoms.append(atom)
        else:
            # Assume everything else is DNA/RNA/Ligand
            # AF3 DNA using standard names DA, DC, DG, DT or simple A, C, G, T
            if resname in ['DA', 'DC', 'DG', 'DT', 'A', 'C', 'G', 'T', 'U']:
                dna_atoms.append(atom)
                
    if not protein_atoms or not dna_atoms:
        return set(), 0, 0
    
    # Calculate interactions
    # Brute force is O(N*M), ok for single docked complex
    interface_residues = set()
    num_contacts = 0
    num_hbonds = 0
    
    # Improve speed using numpy broadcasting if needed, but python loop ok for ~5 files
    prot_coords = np.array([a.get_coord() for a in protein_atoms])
    dna_coords = np.array([a.get_coord() for a in dna_atoms])
    
    # Vectorized distance
    # shape: (P, 3) vs (D, 3) -> (P, D) distance matrix
    # To save memory, do loop over protein atoms
    
    for i, p_atom in enumerate(protein_atoms):
        p_coord = get_coord_np(p_atom)
        dists = np.linalg.norm(dna_coords - p_coord, axis=1)
        
        # Contacts
        contact_mask = dists < dist_cutoff
        if np.any(contact_mask):
            interface_residues.add(p_atom.get_parent().id)
            num_contacts += np.sum(contact_mask)
            
            # H-Bonds (Simplified: Distance < 3.5 between N/O atoms)
            # A real H-bond needs angle, but distance is a good proxy for stability scanning
            if p_atom.element in ['N', 'O']:
                 # Check against DNA N/O atoms
                target_indices = np.where(contact_mask)[0]
                for idx in target_indices:
                    d_atom = dna_atoms[idx]
                    if d_atom.element in ['N', 'O']: # Bondable
                        if dists[idx] < hbond_cutoff:
                            num_hbonds += 1
                            
    return interface_residues, num_contacts, num_hbonds

def get_coord_np(atom):
    return atom.get_coord()

def analyze_folder(folder_path):
    print(f"Analyzing folder: {folder_path}")
    cif_files = sorted(glob.glob(os.path.join(folder_path, "*_model_*.cif")))
    
    results = []
    interface_sets = []
    
    parser = MMCIFParser(QUIET=True)
    
    for cif_file in tqdm(cif_files, desc="Parsing structures"):
        try:
            struct = parser.get_structure("model", cif_file)
            
            # 1. Geometry Metrics
            interface_res, n_contacts, n_hbonds = get_interactions(struct)
            interface_sets.append(interface_res)
            
            # 2. Confidence Metrics (from JSON)
            # Assume json name matches logic: ..._model_0.cif -> ..._summary_confidences_0.json
            base_name = os.path.basename(cif_file)
            # Try to map model_X.cif to summary_confidences_X.json
            # Format: name_model_0.cif -> name_summary_confidences_0.json
            # OR AF3 format: fold_..._model_0.cif
            
            # Replace 'model' with 'summary_confidences' usually works for AF3 zip extraction
            json_name = base_name.replace("model", "summary_confidences").replace(".cif", ".json")
            json_path = os.path.join(os.path.dirname(cif_file), json_name)
            
            iptm = 0.0
            ptm = 0.0
            ranking_score = 0.0
            
            if os.path.exists(json_path):
                with open(json_path) as f:
                    data = json.load(f)
                    # AF3 format: {"ptm": ..., "iptm": ..., "ranking_score": ...}
                    # Check keys
                    iptm = data.get('iptm', 0.0)
                    ptm = data.get('ptm', 0.0)
                    ranking_score = data.get('ranking_score', 0.0)
            
            results.append({
                "Model": base_name,
                "Contacts": n_contacts,
                "H_Bonds": n_hbonds,
                "ipTM": iptm,
                "pTM": ptm,
                "Ranking_Score": ranking_score,
                "Interface_Res_Count": len(interface_res)
            })
            
        except Exception as e:
            print(f"Error processing {cif_file}: {e}")
            
    df = pd.DataFrame(results)
    
    # 3. Binding Site Consistency Check
    # Calculate pairwise overlap
    print("\n--- Binding Site Consistency (Jaccard Index) ---")
    n = len(interface_sets)
    overlap_matrix = np.zeros((n, n))
    
    for i in range(n):
        for j in range(n):
            if i == j:
                overlap_matrix[i, j] = 1.0
            else:
                s1 = interface_sets[i]
                s2 = interface_sets[j]
                if not s1 and not s2:
                     overlap_matrix[i, j] = 0.0
                else:
                    intersect = len(s1.intersection(s2))
                    union = len(s1.union(s2))
                    overlap_matrix[i, j] = intersect / union if union > 0 else 0.0
                    
    avg_consistency = np.mean(overlap_matrix[np.triu_indices(n, k=1)])
    print(f"Average Pairwise Jaccard Index: {avg_consistency:.4f}")
    if avg_consistency > 0.5:
        print(">> High Consistency: Aptamers likely bind the SAME site.")
    elif avg_consistency > 0.2:
        print(">> Moderate Consistency: Some variation in binding pose.")
    else:
        print(">> Low Consistency: Binding site varies significantly.")
        
    print("\n--- Stability Analysis ---")
    print(df.to_string())
    
    # Highlight Best
    best_model = df.loc[df['Ranking_Score'].idxmax()]
    print(f"\nBest Model by AF3 Score: {best_model['Model']}")
    print(f" - ipTM: {best_model['ipTM']}")
    print(f" - H-Bonds: {best_model['H_Bonds']}")
    print(f" - Contacts: {best_model['Contacts']}")

if __name__ == "__main__":
    # Target folder: test/
    # Handle subfolders if 'test' root has them
    base_dir = "test"
    subdirs = [f.path for f in os.scandir(base_dir) if f.is_dir()]
    
    if not subdirs:
        # Check if files in root test
        analyze_folder(base_dir)
    else:
        for subdir in subdirs:
            analyze_folder(subdir)
