import os
import json
import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from tqdm import tqdm
import warnings

# Suppress PDB warnings
warnings.simplefilter('ignore')

def get_interactions(structure, dist_cutoff=4.5, hbond_cutoff=3.5):
    """
    Analyze interactions: Contacts and H-bonds.
    Logic:
    1. Contacts: Distance < 4.5A (Van der Waals proxy)
    2. H-Bonds: Distance < 3.5A between N/O atoms (Strong interaction proxy)
    """
    model = structure[0]
    atoms = list(model.get_atoms())
    
    protein_atoms = []
    others = []
    
    for atom in atoms:
        res = atom.get_parent()
        if is_aa(res, standard=True):
            protein_atoms.append(atom)
        else:
            others.append(atom) # DNA/RNA
                
    if not protein_atoms or not others:
        return set(), 0, 0
    
    interface_residues = set()
    num_contacts = 0
    num_hbonds = 0
    
    # Calculate interactions
    for p_atom in protein_atoms:
        p_coord = p_atom.get_coord()
        # Check against all DNA atoms
        # Optimization: In a real large scale app, use KDTree. Here N is small.
        
        has_contact = False
        for d_atom in others:
            d_coord = d_atom.get_coord()
            dist = np.linalg.norm(p_coord - d_coord)
            
            if dist < dist_cutoff:
                num_contacts += 1
                has_contact = True
                
                # Check H-Bond (N/O to N/O)
                if dist < hbond_cutoff:
                    if p_atom.element in ['N', 'O'] and d_atom.element in ['N', 'O']:
                        num_hbonds += 1
                        
        if has_contact:
            # Record residue ID (Chain, ResNum, InsCode)
            # Tuple: (ChainID, ResID)
            # ResID is (Hetero, SeqNum, InsCode)
            res = p_atom.get_parent()
            interface_residues.add((res.get_parent().id, res.id))
            
    return interface_residues, num_contacts, num_hbonds

def compare_models(file_list):
    print(f"Comparing {len(file_list)} models...")
    
    parser = MMCIFParser(QUIET=True)
    results = []
    headers = []
    interface_sets = []
    
    for file_path in file_list:
        if not os.path.exists(file_path):
            print(f"Warning: File not found: {file_path}")
            # Add dummy placeholder to keep indices aligned ? No, just skip or error.
            # Choosing to error print but continue
            continue
            
        try:
            struct = parser.get_structure("model", file_path)
            
            # Analysis 1: Stability (Physical)
            interface_res, n_contacts, n_hbonds = get_interactions(struct)
            interface_sets.append(interface_res)
            
            # Analysis 2: Confidence (AF3 Metric)
            # Logic: Look for standard AF3 json summary format
            # Path: .../model_0.cif -> .../summary_confidences_0.json
            dirname = os.path.dirname(file_path)
            basename = os.path.basename(file_path)
            
            # Heuristic for AF3 naming
            # fold_p00734_try1_model_0.cif -> fold_p00734_try1_summary_confidences_0.json
            json_name = basename.replace("_model_", "_summary_confidences_").replace(".cif", ".json")
            json_path = os.path.join(dirname, json_name)
            
            iptm = 0.0
            ranking_score = 0.0
            
            if os.path.exists(json_path):
                with open(json_path, 'r') as f:
                    data = json.load(f)
                    iptm = data.get('iptm', 0.0)
                    ranking_score = data.get('ranking_score', 0.0)
            
            # Short name for display
            # extract "try1", "try2" etc
            short_name = basename.split('_model_')[0] 
            if 'try' in short_name:
                 # Extract the 'tryX' part usually at end
                 parts = short_name.split('_')
                 short_name = parts[-1] if 'try' in parts[-1] else short_name
            
            results.append({
                "Trial": short_name,
                "File": basename,
                "ipTM": iptm,
                "H-Bonds": n_hbonds,
                "Contacts": n_contacts,
                "Interface_Res": len(interface_res)
            })
            headers.append(short_name)
            
        except Exception as e:
            print(f"Error analyzing {file_path}: {e}")

    # Results Table
    df = pd.DataFrame(results)
    
    # Analysis 3: Consistency (Jaccard Matrix)
    n = len(interface_sets)
    jaccard_matrix = np.zeros((n, n))
    
    print("\n--- 1. Binding Site Consistency Analysis ---")
    print("Logic: Calculating Jaccard Index (Intersection / Union) of contacting protein residues.")
    print("Scores > 0.5 indicate significant overlap (Same Site).")
    
    for i in range(n):
        for j in range(n):
            s1 = interface_sets[i]
            s2 = interface_sets[j]
            if not s1 and not s2:
                sim = 1.0
            else:
                intersect = len(s1.intersection(s2))
                union = len(s1.union(s2))
                sim = intersect / union if union > 0 else 0.0
            jaccard_matrix[i, j] = sim
            
    # Print Matrix
    j_df = pd.DataFrame(jaccard_matrix, index=headers, columns=headers)
    print("\nJaccard Similarity Matrix:")
    print(j_df.round(2))
    
    # Analyze Consistency
    avg_sim = np.mean(jaccard_matrix[np.triu_indices(n, k=1)])
    print(f"\nAverage Consistency: {avg_sim:.2f}")
    if avg_sim > 0.6:
        print(">> CONCLUSION: High Consensus. All trials converged to the SAME binding site.")
    elif avg_sim > 0.3:
        print(">> CONCLUSION: Partial Consensus. Some trials share sites, others differ.")
    else:
        print(">> CONCLUSION: Low Consensus. Trials are binding to DIFFERENT sites randomly.")

    print("\n--- 2. Binding Stability Analysis ---")
    print("Logic: Evaluated by ipTM (Confidence), H-Bonds (Strong Interactions), and Contacts (Fit).")
    
    # Sort by H-Bonds or ipTM? Usually ipTM is best for AF3 correctness, H-Bonds for affinity potential.
    df_sorted = df.sort_values('ipTM', ascending=False)
    print(df_sorted[['Trial', 'ipTM', 'H-Bonds', 'Contacts', 'Interface_Res']].to_string(index=False))
    
    best = df_sorted.iloc[0]
    print(f"\n>> WINNER: {best['Trial']} (ipTM={best['ipTM']:.2f}, {best['H-Bonds']} H-Bonds)")

if __name__ == "__main__":
    # Specific files requested by user
    files = [
        r"test\fold_p00734_try1\fold_p00734_try1_model_0.cif",
        r"test\fold_p00734_try2\fold_p00734_try2_model_0.cif",
        r"test\fold_p00734_try3\fold_p00734_try3_model_0.cif",
        r"test\fold_p00734_try4\fold_p00734_try4_model_0.cif",
        r"test\fold_p00734_try5\fold_p00734_try5_model_0.cif"
    ]
    
    # Adjust paths to match script location execution (project root)
    compare_models(files)
