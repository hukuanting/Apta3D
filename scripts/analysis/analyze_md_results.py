import pandas as pd
import numpy as np
from Bio.PDB import PDBParser
from pathlib import Path

def calculate_md_quality(pdb_path):
    """
    透過 Bio.PDB 簡單估算模擬後的結合質量
    1. 計算末幀適體與蛋白的最小距離 (判斷是否脫離)
    2. 計算結合介面上的接觸原子數
    """
    if not Path(pdb_path).exists():
        return None
        
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("complex", pdb_path)
    # 假設 Model 0 是初始，Model N 是最後一幀 (PDBReporter 可能只存最後一幀或多幀)
    # 取最後一個 model
    model = list(structure.get_models())[-1]
    
    protein_atoms = [a for a in model.get_atoms() if a.get_parent().get_parent().id != 'L']
    ligand_atoms = [a for a in model.get_atoms() if a.get_parent().get_parent().id == 'L']
    
    if not protein_atoms or not ligand_atoms:
        return None
        
    # 計算最小距離
    min_dist = 999
    contacts = 0
    for l_atom in ligand_atoms:
        for p_atom in protein_atoms:
            dist = np.linalg.norm(l_atom.get_coord() - p_atom.get_coord())
            if dist < min_dist:
                min_dist = dist
            if dist < 0.4: # 4 Angstrom 視為有效接觸
                contacts += 1
                
    return min_dist, contacts

def main():
    results_dir = Path("results/final_screening_results")
    summary_file = results_dir / "final_docking_summary.csv"
    
    if not summary_file.exists():
        print("Summary file not found. Please run comprehensive_validator.py first.")
        return
        
    df = pd.read_csv(summary_file)
    md_scores = []
    
    print("Analyzing MD Trajectories...")
    for idx, row in df.iterrows():
        pdb_path = row['pdb']
        metrics = calculate_md_quality(pdb_path)
        
        if metrics:
            min_dist, contacts = metrics
            # 判斷標準：
            # 1. 最小距離應該 < 0.3 nm (代表有接觸)
            # 2. 接觸數越多越好
            status = "STABLE" if min_dist < 0.4 else "DRIFTED"
            md_scores.append({
                "rank": row['rank'],
                "min_dist_nm": min_dist/10.0, # 轉奈米
                "contact_atoms": contacts,
                "md_status": status
            })
            print(f"Rank {row['rank']}: {status} (Min Dist: {min_dist/10.0:.3f} nm, Contacts: {contacts})")
            
    md_df = pd.DataFrame(md_scores)
    final_df = df.merge(md_df, on="rank")
    final_df.to_csv(results_dir / "final_ranked_candidates_with_md.csv", index=False)
    print(f"\nFinal report saved to: {results_dir / 'final_ranked_candidates_with_md.csv'}")

if __name__ == "__main__":
    main()
