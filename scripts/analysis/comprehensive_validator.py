import pandas as pd
import numpy as np
import os
import subprocess
from pathlib import Path
import sys
import time

# Ensure dependencies are available
sys.path.append(str(Path("scripts/analysis").absolute()))
from analyze_structure_simple import analyze_folding

# --- Configuration ---
RAW_DATA_CSV = Path("results/design_Thrombin_Directed/designed_aptamers_fold_thrombin_model_0.csv")
OUTPUT_DIR = Path("results/final_screening_results")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
DOCKING_SCRIPT = Path("scripts/docking/pipeline_openmm.py")

def calculate_composite_score(df):
    """加權評分：親和力(60%) + 結構穩定度(40%)"""
    df['norm_kd'] = 1 - (df['pred_kd_nm'] - df['pred_kd_nm'].min()) / (df['pred_kd_nm'].max() - df['pred_kd_nm'].min() + 1e-6)
    df['norm_folding'] = (df['folding_ratio'] - df['folding_ratio'].min()) / (df['folding_ratio'].max() - df['folding_ratio'].min() + 1e-6)
    df['norm_spec'] = (df['specificity_dist'] - df['specificity_dist'].min()) / (df['specificity_dist'].max() - df['specificity_dist'].min() + 1e-6)
    df['norm_end_prot'] = df['end_protection_score']
    df['composite_score'] = (df['norm_kd'] * 0.6 + df['norm_folding'] * 0.2 + df['norm_spec'] * 0.1 + df['norm_end_prot'] * 0.1)
    return df

def parse_pdb_final(pdb_path):
    """強健解析器：無視原子編號溢位，識別適體殘基"""
    dna_res = {'DA', 'DC', 'DG', 'DT', 'DA5', 'DC5', 'DG5', 'DT5', 'DA3', 'DC3', 'DG3', 'DT3'}
    models = {}
    curr_m = None
    
    with open(pdb_path, 'r') as f:
        for line in f:
            if line.startswith('MODEL'):
                curr_m = int(line.split()[1])
                models[curr_m] = {'protein': [], 'ligand': []}
            elif line.startswith('ATOM') or line.startswith('HETATM'):
                if curr_m is None: # 處理沒有 MODEL 標籤的單幀 PDB
                    curr_m = 0
                    models[curr_m] = {'protein': [], 'ligand': []}
                
                res, x, y, z = line[17:20].strip(), float(line[30:38]), float(line[38:46]), float(line[46:54])
                if res in dna_res:
                    models[curr_m]['ligand'].append([x, y, z])
                elif res not in {'HOH', 'WAT', 'SOL'}:
                    models[curr_m]['protein'].append([x, y, z])
                    
    # 轉換為 numpy 陣列並過濾掉真正的空模型
    valid_models = {}
    for m in models:
        p_arr, l_arr = np.array(models[m]['protein']), np.array(models[m]['ligand'])
        if len(p_arr) > 0 and len(l_arr) > 0:
            valid_models[m] = {'protein': p_arr, 'ligand': l_arr}
            
    return valid_models

def run_analysis(idx, seq, row, traj_path):
    """計算 Stability 與 PK"""
    models = parse_pdb_final(traj_path)
    if not models:
        res = row.to_dict()
        res.update({"md_status": "ANALYSIS_FAILED", "drift_nm": 99.0, "contacts": 0})
        return res
        
    m_idxs = sorted(models.keys())
    first, last = models[m_idxs[0]], models[m_idxs[-1]]
    
    # Stability (位移分析)
    com_p_start = first['protein'].mean(axis=0)
    com_l_start = first['ligand'].mean(axis=0)
    com_p_end = last['protein'].mean(axis=0)
    com_l_end = last['ligand'].mean(axis=0)
    
    dist_start = np.linalg.norm(com_p_start - com_l_start)
    dist_end = np.linalg.norm(com_p_end - com_l_end)
    drift = dist_end - dist_start
    
    # Contacts (接觸分析)
    contacts = 0
    p_e, l_e = last['protein'], last['ligand']
    # 優化：如果原子太多則抽樣計算
    l_sample = l_e[::2] if len(l_e) > 500 else l_e
    for lc in l_sample:
        dists = np.linalg.norm(p_e - lc, axis=1)
        contacts += np.sum(dists < 4.0) # 4 Angstrom
    
    # PK (Phase 3)
    mw_kda = (len(seq) * 330) / 1000.0
    rg_nm = np.sqrt(np.mean(np.sum((last['ligand'] - last['ligand'].mean(axis=0))**2, axis=1))) / 10.0
    
    # 嚴格判定狀態
    if drift > 5.0: status = "WASHED_AWAY"
    elif drift > 2.0: status = "LOOSE"
    else: status = "STABLE_BINDER"
    
    res = row.to_dict()
    res.update({
        "md_status": status, "drift_nm": float(drift/10.0), "contacts": int(contacts),
        "mw_kda": float(mw_kda), "rg_nm": float(rg_nm), "renal_risk": "HIGH" if mw_kda < 30 else "LOW",
        "pk_suggestion": "Add 40kDa PEG" if mw_kda < 30 else "None"
    })
    return res

def main():
    print("\n" + "="*60 + "\n   FULL PIPELINE: GENERATION -> SCREENING -> MD -> PK\n" + "="*60)
    df = pd.read_csv(RAW_DATA_CSV)
    print(f"[1/3] Screening {len(df)} sequences...")
    df[['nussinov_pairs', 'folding_ratio', 'structure', 'end_protection_score', 'cpg_count', 'has_g4']] = df['sequence'].apply(analyze_folding)
    candidates = calculate_composite_score(df[(df['folding_ratio'] >= 0.35) & (df['cpg_count'] <= 4)].copy())
    top_10 = candidates.sort_values('composite_score', ascending=False).head(10)
    
    print(f"[2/3] Validating TOP 10 on RTX 5080...")
    final_results = []
    for i, (idx, row) in enumerate(top_10.iterrows()):
        print(f" >>> Candidate {i+1}/10 | Index {idx} | Kd {row['pred_kd_nm']:.1f} nM...", end="", flush=True)
        os.environ['TARGET_SEQUENCE'] = row['sequence']
        subprocess.run(["python", str(DOCKING_SCRIPT)], capture_output=True)
        
        traj = Path("data/docking_demo/complex_md_gpu.pdb")
        if traj.exists():
            res_data = run_analysis(idx, row['sequence'], row, traj)
            final_results.append(res_data)
            traj.replace(OUTPUT_DIR / f"rank_{i+1}_idx_{idx}_final.pdb")
            print(f" DONE. [{res_data['md_status']}]")
        else: print(" FAILED.")

    if final_results:
        fdf = pd.DataFrame(final_results)
        fdf.to_csv(OUTPUT_DIR / "FINAL_DRUG_CANDIDATES_REPORT.csv", index=False)
        print(f"\n[3/3] Report Generated: {OUTPUT_DIR / 'FINAL_DRUG_CANDIDATES_REPORT.csv'}")
        print("="*60)

if __name__ == "__main__":
    main()
