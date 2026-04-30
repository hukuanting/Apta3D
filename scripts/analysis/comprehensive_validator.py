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

def kabsch_rmsd(ref_p, tgt_p, ref_l, tgt_l):
    """Align protein (ref_p -> tgt_p) and calculate RMSD of ligand."""
    if len(ref_p) != len(tgt_p) or len(ref_p) < 3:
        return np.sqrt(np.mean(np.sum((ref_l - tgt_l)**2, axis=1)))
    c_ref, c_tgt = ref_p.mean(axis=0), tgt_p.mean(axis=0)
    ref_p_c, tgt_p_c = ref_p - c_ref, tgt_p - c_tgt
    h = np.dot(ref_p_c.T, tgt_p_c)
    u, s, vt = np.linalg.svd(h)
    v = vt.T
    d = np.linalg.det(np.dot(v, u.T))
    e = np.eye(3)
    if d < 0: e[2, 2] = -1
    rot = np.dot(np.dot(v, e), u.T)
    ref_l_aligned = np.dot(ref_l - c_ref, rot.T) + c_tgt
    return np.sqrt(np.mean(np.sum((ref_l_aligned - tgt_l)**2, axis=1)))

def count_hbonds(p_coords, l_coords, p_elements, l_elements, threshold=3.5):
    """Geometric H-bond heuristic"""
    p_mask = np.array([str(e).strip()[:1].upper() in ['N', 'O'] for e in p_elements])
    l_mask = np.array([str(e).strip()[:1].upper() in ['N', 'O'] for e in l_elements])
    p_polar, l_polar = p_coords[p_mask], l_coords[l_mask]
    if len(p_polar) == 0 or len(l_polar) == 0: return 0
    count = 0
    for lp in l_polar:
        count += np.sum(np.linalg.norm(p_polar - lp, axis=1) < threshold)
    return count

def parse_pdb_final(pdb_path):
    """Robust parser identifying residues and elements"""
    dna_res = {'DA', 'DC', 'DG', 'DT', 'DA5', 'DC5', 'DG5', 'DT5', 'DA3', 'DC3', 'DG3', 'DT3', 'A', 'C', 'G', 'T', 'U'}
    models = {}
    curr_m = None
    with open(pdb_path, 'r') as f:
        for line in f:
            if line.startswith('MODEL'):
                curr_m = int(line.split()[1])
                models[curr_m] = {'protein': [], 'ligand': [], 'p_elem': [], 'l_elem': []}
            elif line.startswith('ATOM') or line.startswith('HETATM'):
                if curr_m is None:
                    curr_m = 0
                    if curr_m not in models: models[curr_m] = {'protein': [], 'ligand': [], 'p_elem': [], 'l_elem': []}
                res = line[17:20].strip()
                elem = line[76:78].strip()
                if not elem: elem = line[12:14].strip()[0]
                try: x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                except: continue
                if res in dna_res:
                    models[curr_m]['ligand'].append([x, y, z])
                    models[curr_m]['l_elem'].append(elem)
                elif res not in {'HOH', 'WAT', 'SOL'}:
                    models[curr_m]['protein'].append([x, y, z])
                    models[curr_m]['p_elem'].append(elem)
    valid_models = {}
    for m in models:
        if len(models[m]['protein']) > 0 and len(models[m]['ligand']) > 0:
            valid_models[m] = {
                'protein': np.array(models[m]['protein']), 'ligand': np.array(models[m]['ligand']),
                'p_elem': np.array(models[m]['p_elem']), 'l_elem': np.array(models[m]['l_elem'])
            }
    return valid_models

def run_analysis(idx, seq, row, traj_path):
    """計算 Stability 與 PK"""
    models = parse_pdb_final(traj_path)
    if not models:
        res = row.to_dict()
        res.update({"md_status": "ANALYSIS_FAILED", "drift_nm": 99.0, "contacts": 0, "rmsd_drift": 99.9, "hbond_count": 0})
        return res
        
    m_idxs = sorted(models.keys())
    first, last = models[m_idxs[0]], models[m_idxs[-1]]
    
    # Precise Stability (RMSD)
    rmsd = kabsch_rmsd(first['protein'], last['protein'], first['ligand'], last['ligand'])
    
    # Legacy Drift
    com_p_start, com_l_start = first['protein'].mean(axis=0), first['ligand'].mean(axis=0)
    com_p_end, com_l_end = last['protein'].mean(axis=0), last['ligand'].mean(axis=0)
    drift = abs(np.linalg.norm(com_p_end - com_l_end) - np.linalg.norm(com_p_start - com_l_start))
    
    # H-Bonds
    hbonds = count_hbonds(last['protein'], last['ligand'], last['p_elem'], last['l_elem'])
    
    # Contacts
    contacts = 0
    p_e, l_e = last['protein'], last['ligand']
    l_sample = l_e[::2] if len(l_e) > 500 else l_e
    for lc in l_sample:
        contacts += np.sum(np.linalg.norm(p_e - lc, axis=1) < 4.0)
    
    # PK
    mw_kda = (len(seq) * 330) / 1000.0
    rg_nm = np.sqrt(np.mean(np.sum((last['ligand'] - last['ligand'].mean(axis=0))**2, axis=1))) / 10.0
    
    # Strict Determination
    if rmsd > 10.0: status = "WASHED_AWAY"
    elif rmsd > 5.0: status = "LOOSE"
    else: status = "STABLE_BINDER"
    
    # Binding Energy
    binding_energy = 0.0
    stats_file = Path(traj_path).parent / 'sim_stats.json'
    if stats_file.exists():
        try:
            import json
            with open(stats_file, 'r') as f:
                binding_energy = json.load(f).get('binding_energy_kcal', 0.0)
        except: pass
    
    res = row.to_dict()
    res.update({
        "md_status": status, "drift_nm": float(drift/10.0), "rmsd_drift": float(rmsd), "hbond_count": int(hbonds),
        "contacts": int(contacts), "mw_kda": float(mw_kda), "rg_nm": float(rg_nm), "renal_risk": "HIGH" if mw_kda < 30 else "LOW",
        "pk_suggestion": "Add 40kDa PEG" if mw_kda < 30 else "None", "binding_energy_kcal": float(binding_energy)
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
