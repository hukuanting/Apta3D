import pandas as pd
import numpy as np
import os
from pathlib import Path

def parse_pdb_robust_final(pdb_path):
    """
    強健解析器：無視 A000 溢位，識別適體殘基。
    """
    models = {}
    current_model = 0
    p_coords, l_coords = [], []
    dna_res = {'DA', 'DC', 'DG', 'DT', 'DA5', 'DC5', 'DG5', 'DT5', 'DA3', 'DC3', 'DG3', 'DT3'}
    
    with open(pdb_path, 'r') as f:
        for line in f:
            if line.startswith('MODEL'):
                try: current_model = int(line.split()[1])
                except: current_model += 1
                p_coords, l_coords = [], []
            elif line.startswith('ATOM') or line.startswith('HETATM'):
                res_name = line[17:20].strip()
                try:
                    x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                    coord = [x, y, z]
                    if res_name in dna_res: l_coords.append(coord)
                    elif res_name not in {'HOH', 'WAT', 'SOL'}: p_coords.append(coord)
                except: continue
            elif line.startswith('ENDMDL'):
                if p_coords or l_coords:
                    models[current_model] = {'protein': np.array(p_coords), 'ligand': np.array(l_coords)}
    if not models and (p_coords or l_coords):
        models[0] = {'protein': np.array(p_coords), 'ligand': np.array(l_coords)}
    return models

def estimate_pk_metrics(sequence, ligand_coords):
    """
    [PHASE 3] 計算 PK 代理指標
    """
    mw_kda = (len(sequence) * 330) / 1000.0
    
    rg_nm = 0.0
    if len(ligand_coords) > 0:
        center = ligand_coords.mean(axis=0)
        dists_sq = np.sum((ligand_coords - center)**2, axis=1)
        rg_nm = np.sqrt(np.mean(dists_sq)) / 10.0
        
    renal_risk = "HIGH" if mw_kda < 30 else "LOW"
    pk_suggestion = "Add 40kDa PEG" if mw_kda < 30 else "Stable"
    
    return {
        "mw_kda": mw_kda,
        "rg_nm": rg_nm,
        "renal_clearance_risk": renal_risk,
        "pk_suggestion": pk_suggestion
    }

def run_full_report():
    raw_csv = "results/design_Thrombin_Directed/designed_aptamers_fold_thrombin_model_0.csv"
    output_dir = Path("results/final_screening_results")
    df = pd.read_csv(raw_csv)
    
    results = []
    print("Recalculating FULL report (Stability + PK)...")
    
    for pdb_path in output_dir.glob("*.pdb"):
        # 匹配 _md.pdb 或 _final.pdb
        if not (pdb_path.name.endswith("_md.pdb") or pdb_path.name.endswith("_final.pdb")): continue
        
        models = parse_pdb_robust_final(pdb_path)
        if not models: continue
        
        m_idxs = sorted(models.keys())
        first, last = models[m_idxs[0]], models[m_idxs[-1]]
        
        # 1. 穩定性分析
        dist_start = np.linalg.norm(first['protein'].mean(axis=0) - first['ligand'].mean(axis=0))
        dist_end = np.linalg.norm(last['protein'].mean(axis=0) - last['ligand'].mean(axis=0))
        drift = dist_end - dist_start
        
        p_end, l_end = last['protein'], last['ligand']
        contacts = 0
        l_sub = l_end[::2] if len(l_end) > 500 else l_end
        for lc in l_sub:
            contacts += np.sum(np.linalg.norm(p_end - lc, axis=1) < 4.0)
            
        status = "STABLE_BINDER"
        if drift > 5.0: status = "WASHED_AWAY"
        elif drift > 2.0: status = "LOOSE"
        
        # 2. 提取 Index
        # 格式: rank_{rank}_idx_{idx}_md.pdb 或 rank_{rank}_idx_{idx}_final.pdb
        try: idx = int(pdb_path.name.split('_idx_')[1].split('_')[0])
        except: continue
        
        seq = df.iloc[idx]['sequence']
        
        # 3. PK 分析
        pk = estimate_pk_metrics(seq, last['ligand'])
        
        res = {
            "idx": idx,
            "md_status": status,
            "dist_change_nm": drift / 10.0,
            "contact_atoms": int(contacts),
            "stability_score": max(0, 100 - drift * 10)
        }
        res.update(pk)
        results.append(res)

    if results:
        res_df = pd.DataFrame(results)
        # 合併 AI 預測數據
        final_df = res_df.merge(df, left_on="idx", right_index=True, how="left")
        
        # 最終權重排名
        final_df['final_rank_score'] = (final_df['md_status'] == 'STABLE_BINDER').astype(int)*1000 + final_df['contact_atoms']
        final_df = final_df.sort_values('final_rank_score', ascending=False)
        
        report_path = output_dir / "FINAL_VALIDATED_REPORT_V2.csv"
        final_df.to_csv(report_path, index=False)
        print(f"\nSUCCESS! Enhanced report saved to: {report_path}")
        print("\nNew Columns added: mw_kda, rg_nm, renal_clearance_risk, pk_suggestion")
    else:
        print("No MD files found to process.")

if __name__ == "__main__":
    run_full_report()