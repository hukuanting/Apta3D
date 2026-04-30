import streamlit as st
import pandas as pd
import subprocess
import os
import sys
import shutil
import logging
from pathlib import Path
import numpy as np

# Initialize logging for app.py
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

# Set page config
st.set_page_config(page_title="AptaGen-3D 智慧適體設計系統", layout="wide")

# Add scripts folder to path for imports
PROJECT_ROOT = Path(__file__).parent
sys.path.append(str(PROJECT_ROOT))
sys.path.append(str(PROJECT_ROOT / "scripts/analysis"))

try:
    from scripts.analysis.analyze_structure_simple import analyze_folding
except ImportError:
    st.error("Could not import analysis scripts. Please run this app from the project root.")

# --- Helper Functions ---

def run_command_live(command):
    """Run command and stream output to Streamlit."""
    process = subprocess.Popen(
        command,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT, # Merge stderr into stdout
        text=True,
        bufsize=1,
        universal_newlines=True,
        shell=True
    )
    
    stdout_placeholder = st.empty()
    progress_bar = st.progress(0)
    
    output_log = []
    
    while True:
        # Read line by line
        output = process.stdout.readline()
        if output == '' and process.poll() is not None:
            break
            
        if output:
            line_str = output.strip()
            # Check for progress marker
            if line_str.startswith("__PROGRESS__"):
                try:
                    parts = line_str.replace("__PROGRESS__", "").split("/")
                    current = int(parts[0])
                    total = int(parts[1])
                    progress_bar.progress(min(current / total, 1.0))
                except:
                    pass
            else:
                # Normal log line
                output_log.append(line_str)
                # Keep only last 20 lines for cleaner UI
                stdout_placeholder.code("\n".join(output_log[-20:]), language="bash")
            
    progress_bar.empty() # Remove bar when done
    return process.returncode

def kabsch_rmsd(ref_p, tgt_p, ref_l, tgt_l):
    """
    Align protein (ref_p -> tgt_p) and calculate RMSD of ligand (ref_l -> tgt_l).
    """
    if len(ref_p) != len(tgt_p) or len(ref_p) < 3:
        return np.sqrt(np.mean(np.sum((ref_l - tgt_l)**2, axis=1))) # Fallback to raw RMSD

    # 1. Center both proteins
    c_ref = ref_p.mean(axis=0)
    c_tgt = tgt_p.mean(axis=0)
    ref_p_c = ref_p - c_ref
    tgt_p_c = tgt_p - c_tgt
    
    # 2. SVD for rotation matrix
    h = np.dot(ref_p_c.T, tgt_p_c)
    u, s, vt = np.linalg.svd(h)
    v = vt.T
    d = np.linalg.det(np.dot(v, u.T))
    e = np.eye(3)
    if d < 0: e[2, 2] = -1
    rot = np.dot(np.dot(v, e), u.T)
    
    # 3. Apply to ligand
    ref_l_aligned = np.dot(ref_l - c_ref, rot.T) + c_tgt
    
    # 4. Calculate RMSD
    rmsd = np.sqrt(np.mean(np.sum((ref_l_aligned - tgt_l)**2, axis=1)))
    return rmsd

def count_hbonds(p_coords, l_coords, p_elements, l_elements, threshold=3.5):
    """Simple geometric H-bond heuristic between polar atoms (N, O)"""
    # Polar elements: N=7, O=8 (or just check first char of element string)
    p_mask = np.array([str(e).strip()[:1].upper() in ['N', 'O'] for e in p_elements])
    l_mask = np.array([str(e).strip()[:1].upper() in ['N', 'O'] for e in l_elements])
    
    p_polar = p_coords[p_mask]
    l_polar = l_coords[l_mask]
    
    if len(p_polar) == 0 or len(l_polar) == 0: return 0
    
    count = 0
    for lp in l_polar:
        dists = np.linalg.norm(p_polar - lp, axis=1)
        count += np.sum(dists < threshold)
    return count

def parse_pdb_final(pdb_path):
    """Robust parser for PDB to extract protein and ligand coordinates."""
    # Extended DNA residue set to include all possible names
    dna_res = {
        'DA', 'DC', 'DG', 'DT', 'DU',  # Standard
        'DA5', 'DC5', 'DG5', 'DT5',     # 5' terminal
        'DA3', 'DC3', 'DG3', 'DT3',     # 3' terminal
        'A', 'C', 'G', 'T', 'U',        # Single letter (sometimes used)
        'ADE', 'CYT', 'GUA', 'THY'      # Alternative naming
    }
    models = {}
    curr_m = None
    
    with open(pdb_path, 'r') as f:
        for line in f:
            if line.startswith('MODEL'):
                curr_m = int(line.split()[1])
                models[curr_m] = {'protein': [], 'ligand': [], 'p_elem': [], 'l_elem': []}
            elif line.startswith('ATOM') or line.startswith('HETATM'):
                if curr_m is None: # 
                    curr_m = 0
                    if curr_m not in models:
                        models[curr_m] = {'protein': [], 'ligand': [], 'p_elem': [], 'l_elem': []}
                
                res = line[17:20].strip()
                # Elements are in 76-78, or fallback to name in 12-16
                elem = line[76:78].strip()
                if not elem: elem = line[12:14].strip()[0]

                try:
                    x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                except ValueError:
                    continue

                if res in dna_res:
                    models[curr_m]['ligand'].append([x, y, z])
                    models[curr_m]['l_elem'].append(elem)
                elif res not in {'HOH', 'WAT', 'SOL'}:
                    models[curr_m]['protein'].append([x, y, z])
                    models[curr_m]['p_elem'].append(elem)
                    
    valid_models = {}
    for m in models:
        p_arr, l_arr = np.array(models[m]['protein']), np.array(models[m]['ligand'])
        p_e, l_e = np.array(models[m]['p_elem']), np.array(models[m]['l_elem'])
        if len(p_arr) > 0 and len(l_arr) > 0:
            valid_models[m] = {'protein': p_arr, 'ligand': l_arr, 'p_elem': p_e, 'l_elem': l_e}
            
    return valid_models

def calculate_composite_score(df):
    """
    Weighted Score: 
    - Affinity (Kd): 50%
    - Folding Ratio: 25%
    - Specificity: 15%
    - End Protection: 10%
    """
    if df.empty: return df
    
    # Avoid div by zero
    kd_min, kd_max = df['pred_kd_nm'].min(), df['pred_kd_nm'].max()
    fold_min, fold_max = df['folding_ratio'].min(), df['folding_ratio'].max()
    spec_min, spec_max = df['specificity_dist'].min(), df['specificity_dist'].max()
    
    df['norm_kd'] = 1 - (df['pred_kd_nm'] - kd_min) / (kd_max - kd_min + 1e-6)
    df['norm_folding'] = (df['folding_ratio'] - fold_min) / (fold_max - fold_min + 1e-6)
    df['norm_spec'] = (df['specificity_dist'] - spec_min) / (spec_max - spec_min + 1e-6)
    df['norm_end_prot'] = df['end_protection_score']
    
    # New Optimized Weights
    df['composite_score'] = (
        df['norm_kd'] * 0.50 + 
        df['norm_folding'] * 0.25 + 
        df['norm_spec'] * 0.15 + 
        df['norm_end_prot'] * 0.10
    )
    return df

def _safe_minmax(series, higher_is_better=True):
    if series is None or len(series) == 0:
        return series
    vmin, vmax = series.min(), series.max()
    if vmax - vmin < 1e-9:
        return series * 0.0 + 0.5
    if higher_is_better:
        return (series - vmin) / (vmax - vmin)
    return 1.0 - (series - vmin) / (vmax - vmin)

def _structure_vector(structure):
    if not structure:
        return np.zeros(4, dtype=float)
    s = str(structure)
    length = max(len(s), 1)
    paired = s.count('(')
    pairing_ratio = paired / length
    max_stem = max((len(run) for run in s.replace(')', '(').split('.')), default=0)
    max_loop = max((len(run) for run in s.split('(') if run), default=0)
    return np.array([length, pairing_ratio, max_stem, max_loop], dtype=float)

def _kmer_vector(seq, k=4):
    seq = str(seq).upper()
    alphabet = "ACGT"
    if len(seq) < k:
        return np.zeros(len(alphabet) ** k, dtype=float)
    if not hasattr(_kmer_vector, "_cache") or _kmer_vector._cache.get("k") != k:
        kmers = ["".join(p) for p in np.array(np.meshgrid(*([list(alphabet)]*k))).T.reshape(-1, k)]
        _kmer_vector._cache = {"k": k, "index": {kmer: i for i, kmer in enumerate(kmers)}, "size": len(kmers)}
    index = _kmer_vector._cache["index"]
    vec = np.zeros(_kmer_vector._cache["size"], dtype=float)
    for i in range(len(seq) - k + 1):
        kmer = seq[i:i+k]
        if set(kmer) <= set(alphabet):
            vec[index[kmer]] += 1.0
    norm = np.linalg.norm(vec)
    if norm > 0:
        vec /= norm
    return vec

def _cosine_distance(a, b):
    if a is None or b is None:
        return 0.0
    na = np.linalg.norm(a)
    nb = np.linalg.norm(b)
    if na == 0 or nb == 0:
        return 0.0
    return 1.0 - float(np.dot(a, b) / (na * nb))

def select_top_spr(df, top_n=5, w_struct_bonus=0.05, w_kmer_bonus=0.05):
    if df.empty:
        return df, []

    # Base scores (aptamer development priority)
    md_score = _safe_minmax(df.get('rmsd_drift', pd.Series([0]*len(df))), higher_is_better=False)
    md_score = md_score * 0.5 + _safe_minmax(df.get('drift_nm', pd.Series([0]*len(df))), higher_is_better=False) * 0.2
    md_score = md_score + _safe_minmax(df.get('contacts', pd.Series([0]*len(df))), higher_is_better=True) * 0.2
    md_score = md_score + _safe_minmax(df.get('hbond_count', pd.Series([0]*len(df))), higher_is_better=True) * 0.1

    struct_score = _safe_minmax(df.get('folding_ratio', pd.Series([0]*len(df))), higher_is_better=True) * 0.6
    struct_score = struct_score + _safe_minmax(df.get('end_protection_score', pd.Series([0]*len(df))), higher_is_better=True) * 0.4

    kd_score = _safe_minmax(df.get('pred_kd_nm', pd.Series([0]*len(df))), higher_is_better=False)
    spec_score = _safe_minmax(df.get('specificity_dist', pd.Series([0]*len(df))), higher_is_better=True)

    base_score = (md_score * 0.4) + (struct_score * 0.3) + (kd_score * 0.2) + (spec_score * 0.1)
    df = df.copy()
    df['spr_base_score'] = base_score
    df['diversity_struct_bonus'] = 0.0
    df['diversity_kmer_bonus'] = 0.0
    df['spr_score'] = df['spr_base_score']

    # Diversity bonuses (structure + k-mer)
    struct_vecs = [ _structure_vector(s) for s in df.get('structure', pd.Series([""]*len(df))) ]
    kmer_vecs = [ _kmer_vector(s) for s in df.get('sequence', pd.Series([""]*len(df))) ]
    idx_to_pos = {idx: pos for pos, idx in enumerate(df.index)}

    selected_idx = []
    remaining = set(df.index.tolist())
    for _ in range(min(top_n, len(df))):
        best_idx = None
        best_score = -1e9
        best_bonus_struct = 0.0
        best_bonus_kmer = 0.0
        for idx in list(remaining):
            if not selected_idx:
                div_struct = 0.0
                div_kmer = 0.0
            else:
                i_pos = idx_to_pos[idx]
                div_struct = float(np.mean([_cosine_distance(struct_vecs[i_pos], struct_vecs[idx_to_pos[j]]) for j in selected_idx]))
                div_kmer = float(np.mean([_cosine_distance(kmer_vecs[i_pos], kmer_vecs[idx_to_pos[j]]) for j in selected_idx]))

            bonus_struct = w_struct_bonus * div_struct
            bonus_kmer = w_kmer_bonus * div_kmer
            total_score = df.at[idx, 'spr_base_score'] + bonus_struct + bonus_kmer
            if total_score > best_score:
                best_score = total_score
                best_idx = idx
                best_bonus_struct = bonus_struct
                best_bonus_kmer = bonus_kmer

        df.at[best_idx, 'diversity_struct_bonus'] = best_bonus_struct
        df.at[best_idx, 'diversity_kmer_bonus'] = best_bonus_kmer
        df.at[best_idx, 'spr_score'] = df.at[best_idx, 'spr_base_score'] + best_bonus_struct + best_bonus_kmer
        selected_idx.append(best_idx)
        remaining.remove(best_idx)

    return df, selected_idx

def analyze_md_results(idx, seq, row, traj_path):
    """Calculate Stability & PK status from MD trajectory"""
    models = parse_pdb_final(traj_path)
    if not models:
        res = row.to_dict()
        res.update({"md_status": "ANALYSIS_FAILED", "drift_nm": 99.0, "contacts": 0, "binding_energy_kcal": 0.0, "rmsd_drift": 99.9, "hbond_count": 0})
        return res
        
    m_idxs = sorted(models.keys())
    first, last = models[m_idxs[0]], models[m_idxs[-1]]
    
    # Stability: Calculate TRUE RMSD after protein alignment
    rmsd_val = kabsch_rmsd(
        first['protein'], last['protein'],
        first['ligand'], last['ligand']
    )
    
    # Legacy COM-based drift for backwards compatibility in reports
    com_p_start = first['protein'].mean(axis=0)
    com_l_start = first['ligand'].mean(axis=0)
    com_p_end = last['protein'].mean(axis=0)
    com_l_end = last['ligand'].mean(axis=0)
    dist_start = np.linalg.norm(com_p_start - com_l_start)
    dist_end = np.linalg.norm(com_p_end - com_l_end)
    drift_val = abs(dist_end - dist_start)
    
    # Hydrogen Bonds
    hbond_count = count_hbonds(last['protein'], last['ligand'], last['p_elem'], last['l_elem'])
    
    # Contacts
    contacts = 0
    p_e, l_e = last['protein'], last['ligand']
    l_sample = l_e[::2] if len(l_e) > 500 else l_e
    for lc in l_sample:
        dists = np.linalg.norm(p_e - lc, axis=1)
        contacts += np.sum(dists < 4.0) # 4 Angstrom
    
    # PK
    mw_kda = (len(seq) * 330) / 1000.0
    rg_nm = np.sqrt(np.mean(np.sum((last['ligand'] - last['ligand'].mean(axis=0))**2, axis=1))) / 10.0
    
    # Status Determination
    # RMSD can be misleading for flexible aptamers; use drift + contacts + H-bonds as primary signal.
    has_g4 = bool(row.get('has_g4', False))
    if drift_val <= 1.5 and contacts >= 50 and hbond_count >= 2:
        status = "STABLE_BINDER"
    elif drift_val <= 2.5 and contacts >= 20:
        status = "LOOSE"
    else:
        # Fall back to RMSD only if contact signals are weak
        if rmsd_val > 10.0:
            status = "WASHED_AWAY"
        elif rmsd_val > 5.0:
            status = "LOOSE"
        else:
            status = "STABLE_BINDER"
    
    # Read Binding Energy
    binding_energy = 0.0
    stats_file = Path(traj_path).parent / 'sim_stats.json'
    if stats_file.exists():
        try:
            import json
            with open(stats_file, 'r') as f:
                stats = json.load(f)
            binding_energy = stats.get('binding_energy_kcal', 0.0)
        except Exception: pass
    
    res = row.to_dict()
    res.update({
        "candidate_id": idx,
        "md_status": status, 
        "drift_nm": float(drift_val/10.0), # Original column
        "rmsd_drift": float(rmsd_val),    # New precise column
        "hbond_count": int(hbond_count),
        "contacts": int(contacts),
        "mw_kda": float(mw_kda), 
        "rg_nm": float(rg_nm), 
        "renal_risk": "HIGH" if mw_kda < 30 else "LOW",
        "pk_suggestion": "Add 40kDa PEG" if mw_kda < 30 else "None",
        "binding_energy_kcal": float(binding_energy)
    })
    return res


# --- UI Layout ---

st.title("🧬 AptaGen-3D 智慧適體設計系統")

st.markdown("""
歡迎使用 AptaGen-3D。本系統結合深度學習與分子模擬，協助您快速設計與篩選高親和力 DNA 適體。
- **Step 1 設計**: 輸入蛋白質結構，生成候選適體序列。
- **Step 2 篩選**: 模擬 SPR 環境，進行結構分析與虛擬篩選，預測結合能力。
""")

tab1, tab2 = st.tabs(["1️⃣ 設計階段 (Design)", "2️⃣ 篩選與驗證 (Validation)"])

# ==========================================
# TAB 1: INFERENCE
# ==========================================
with tab1:
    st.header("Step 1: 適體設計 (Design)")
    
    col1, col2 = st.columns(2)
    
    with col1:
        st.subheader("📂 輸入檔案 (Inputs)")
        protein_file = st.file_uploader("上傳目標蛋白質 (PDB/CIF)", type=['pdb', 'cif'], help="請上傳乾淨的蛋白質結構檔 (移除水分子與配體)")
        interface_file = st.file_uploader("上傳參考複合體 (CIF) [選填]", type=['cif'], help="若有已知結合位點的複合體結構，可上傳以引導設計")
        
        # Checkpoint selection
        st.write("模型權重 (Model Checkpoint)")
        checkpoint_file = st.file_uploader("上傳模型權重檔 (.pt)", type=['pt'])
        
    with col2:
        st.subheader("⚙️ 參數設定 (Parameters)")
        
        # Generation Mode Selection
        mode = st.radio("生成模式 (Generation Mode)", ["固定長度 (Fixed Length)", "長度掃描 (Length Scanning)"], horizontal=True)
        
        # Default hidden parameters
        temp = 1.0
        top_p = 0.9

        if "Fixed" in mode:
            num_samples = st.number_input("生成數量 (Number of sequences)", 1, 1000, 50)
            fixed_len = st.slider("序列長度 (Sequence length)", 0, 200, 40)
            sweep_args = ["--fixed_len", str(fixed_len)]
        else:
            min_len, max_len = st.slider("長度範圍 (Length range)", 0, 200, (20, 60))
            num_samples = st.number_input("每個長度生成幾個樣本 (Samples per length)", 1, 100, 3)
            sweep_args = ["--sweep_mode", "--min_len", str(min_len), "--max_len", str(max_len)]
        
        with st.expander("進階設定 (Advanced)", expanded=False):
            temp = st.slider("採樣溫度 (Temperature)", 0.1, 2.0, 1.0, 0.1, help="較高溫度會產生更多樣化的序列，但可能降低準確度")
            top_p = st.slider("Top P (Nucleus Sampling)", 0.0, 1.0, 0.9, 0.05)

    if st.button("🚀 開始設計 (Run Inference)", type="primary"):
        if not protein_file or not checkpoint_file:
            st.error("❌ 請上傳 [目標蛋白質] 與 [模型權重] 檔案！")
        else:
            # Save files to temp
            temp_dir = Path("temp_ui_uploads")
            temp_dir.mkdir(exist_ok=True)
            
            p_path = temp_dir / protein_file.name
            with open(p_path, "wb") as f:
                f.write(protein_file.getbuffer())

            ckpt_path = temp_dir / checkpoint_file.name
            with open(ckpt_path, "wb") as f:
                f.write(checkpoint_file.getbuffer())
                
            # Store in session state for next tab
            st.session_state['current_protein_path'] = str(p_path)
            
            cmd = [
                sys.executable, "scripts/inference/design_aptamers_v2.py",
                "--protein_file", str(p_path),
                "--checkpoint", str(ckpt_path),
                "--num_samples", str(num_samples),
                "--temperature", str(temp),
                "--top_p", str(top_p),
                "--output_dir", "results/ui_inference"
            ] + sweep_args
            
        if interface_file:
            i_path = temp_dir / interface_file.name
            with open(i_path, "wb") as f:
                f.write(interface_file.getbuffer())
            cmd += ["--interface_complex", str(i_path)]
            st.session_state['current_interface_path'] = str(i_path)
                
            st.text("Executing Command:")
            st.code(" ".join(cmd))
            
            with st.spinner("Running Inference... This may take a while."):
                run_command_live(" ".join(cmd))
                
            # Check results
            expected_csv = Path("results/ui_inference") / f"designed_aptamers_{p_path.stem}.csv"
            if expected_csv.exists():
                st.success("Design Complete!")
                df = pd.read_csv(expected_csv)
                st.dataframe(df.head(20))
                st.session_state['latest_results_csv'] = str(expected_csv)
            else:
                st.error("Output CSV not found. Check logs.")

# ==========================================
# TAB 2: SCREENING
# ==========================================

with tab2:
    st.header("Step 2: Screening & Validation")

    st.subheader("1. Load Candidates")
    default_csv = st.session_state.get('latest_results_csv', '')
    csv_file_uploader = st.file_uploader("Upload Design Results (CSV)", type=['csv'])

    df_screen = None
    if csv_file_uploader:
        df_screen = pd.read_csv(csv_file_uploader)
    elif default_csv and os.path.exists(default_csv):
        st.info(f"Auto-loaded design CSV: {default_csv}")
        df_screen = pd.read_csv(default_csv)

    if df_screen is None:
        st.warning("Please upload a CSV or run Step 1 first.")
        st.stop()

    st.write(f"Loaded {len(df_screen)} candidates")

    st.subheader("2. Screening Settings")
    with st.expander("SPR Immobilization", expanded=False):
        st.info("Set how the aptamer is immobilized for SPR simulation.")
        tether_choice = st.radio(
            "Immobilization Site",
            ["Free Solution", "5' Tethered", "3' Tethered"],
            index=0
        )
        tether_arg = "none"
        if "5'" in tether_choice:
            tether_arg = "5prime"
        elif "3'" in tether_choice:
            tether_arg = "3prime"

    with st.expander("Screening Parameters", expanded=True):
        col_p1, col_p2 = st.columns(2)
        with col_p1:
            top_n = st.slider("Top N Candidates", min_value=1, max_value=50, value=10, step=1)
        with col_p2:
            sim_fidelity_options = {
                "Fast (~2 min)": 125000,
                "Standard (~4 min)": 250000,
                "High Accuracy (~8 min)": 500000
            }
            sim_fidelity_choice = st.selectbox("Simulation Fidelity", list(sim_fidelity_options.keys()), index=1)
            sim_steps = sim_fidelity_options[sim_fidelity_choice]
            salt_molar = st.slider("Implicit Solvent Salt (M)", min_value=0.01, max_value=0.50, value=0.15, step=0.01)

    with st.expander("Metric Glossary", expanded=False):
        st.markdown("""
**Key Metrics**
- `folding_ratio`, `end_protection_score`, `has_g4`: structural stability indicators
- `rmsd_drift`, `drift_nm`, `contacts`, `hbond_count`: MD stability signals
- `binding_energy_kcal`: MM/GBSA energy estimate
- `spr_score`: final ranking score for SPR-friendly candidates
""")

    st.subheader("3. Protein & Binding Site")
    protein_path = st.session_state.get('current_protein_path', '')
    interface_path = st.session_state.get('current_interface_path', '')
    if not protein_path or not os.path.exists(protein_path):
        st.error("Original protein file missing. Please re-upload in Step 1 or enter a path.")
        protein_path = st.text_input("Manual Path to Protein File")

    if not protein_path or not os.path.exists(protein_path):
        st.stop()

    if not interface_path or not os.path.exists(interface_path):
        interface_path = st.text_input("Optional: Path to Protein-DNA Complex (for site docking)", value="")

    # Session state initialization
    if 'screening_state' not in st.session_state:
        st.session_state.screening_state = 'IDLE'  # IDLE, RUNNING, PAUSED, DONE
    if 'docking_idx' not in st.session_state:
        st.session_state.docking_idx = 0
    if 'docking_results' not in st.session_state:
        st.session_state.docking_results = []
    if 'top_10_candidates' not in st.session_state:
        st.session_state.top_10_candidates = None

    st.subheader("4. Control Panel")
    col_ctrl_1, col_ctrl_2, col_ctrl_3 = st.columns(3)

    with col_ctrl_1:
        if st.session_state.screening_state == 'IDLE':
            if st.button("Start Screening", type="primary"):
                status_text = st.empty()
                status_text.write("Analyzing folding and filtering...")

                results = []
                for _, row in df_screen.iterrows():
                    try:
                        res = analyze_folding(row['sequence'])
                        results.append(res.values)
                    except Exception:
                        results.append([0, 0, "", 0, 0, False])

                cols = ['nussinov_pairs', 'folding_ratio', 'structure', 'end_protection_score', 'cpg_count', 'has_g4']
                fold_df = pd.DataFrame(results, columns=cols)
                df_updated = pd.concat([df_screen, fold_df], axis=1)

                candidates = df_updated[
                    ((df_updated['folding_ratio'] >= 0.35) | (df_updated['has_g4'])) &
                    (df_updated['cpg_count'] <= 4)
                ].copy()

                candidates = calculate_composite_score(candidates)
                top_candidates = candidates.sort_values('composite_score', ascending=False).head(top_n)

                st.session_state.top_10_candidates = top_candidates
                st.session_state.docking_idx = 0
                st.session_state.docking_results = []
                st.session_state.sim_steps = sim_steps
                st.session_state.salt_molar = salt_molar
                st.session_state.screening_state = 'RUNNING'
                st.rerun()

    with col_ctrl_2:
        if st.session_state.screening_state == 'RUNNING':
            if st.button("Pause"):
                st.session_state.screening_state = 'PAUSED'
                st.rerun()
        elif st.session_state.screening_state == 'PAUSED':
            if st.button("Resume"):
                st.session_state.screening_state = 'RUNNING'
                st.rerun()

    with col_ctrl_3:
        if st.session_state.screening_state in ['RUNNING', 'PAUSED']:
            if st.button("Stop"):
                st.session_state.screening_state = 'DONE'
                st.rerun()

    st.subheader("5. Progress & Results")
    if st.session_state.top_10_candidates is not None:
        st.dataframe(st.session_state.top_10_candidates)

        total_cands = len(st.session_state.top_10_candidates)
        completed = len(st.session_state.docking_results)
        if total_cands > 0:
            st.progress(completed / total_cands)
        st.write(f"Progress: {completed}/{total_cands}")

        if st.session_state.docking_results:
            res_df = pd.DataFrame(st.session_state.docking_results)
            st.subheader("Real-time Docking Results")
            st.dataframe(res_df, use_container_width=True)

    # Background processing loop
    if st.session_state.screening_state == 'RUNNING':
        if st.session_state.top_10_candidates is not None and st.session_state.docking_idx < len(st.session_state.top_10_candidates):
            idx = st.session_state.docking_idx
            row = st.session_state.top_10_candidates.iloc[idx]
            seq = row['sequence']
            cand_id = row.name

            with st.spinner(f"Docking Candidate {idx+1}/{len(st.session_state.top_10_candidates)}: {seq[:10]}..."):
                output_dir = Path("results/final_screening_results")
                output_dir.mkdir(parents=True, exist_ok=True)
                docking_script = "scripts/docking/parameterized_docking.py"
                cand_dir = output_dir / f"cand_{cand_id}"

                current_sim_steps = st.session_state.get('sim_steps', 250000)
                current_salt_molar = st.session_state.get('salt_molar', 0.15)
                cmd = [
                    sys.executable, docking_script,
                    "--receptor", protein_path,
                    "--sequence", seq,
                    "--output_dir", str(cand_dir),
                    "--tether_mode", tether_arg,
                    "--steps", str(current_sim_steps),
                    "--salt_molar", str(current_salt_molar)
                ]
                if interface_path:
                    cmd += ["--site_complex", interface_path]

                proc = subprocess.run(cmd, capture_output=True, text=True)
                traj_file = cand_dir / "complex_md_final.pdb"
                if traj_file.exists():
                    res_data = analyze_md_results(cand_id, seq, row, traj_file)
                    st.session_state.docking_results.append(res_data)
                else:
                    st.error(f"Docking failed for {seq}. Check logs for details.")
                    if proc.stderr:
                        logger.error(f"Docking Error ({seq}): {proc.stderr}")
                    fail_data = row.to_dict()
                    fail_data.update({
                        'candidate_id': cand_id,
                        'md_status': 'FAILED',
                        'rmsd_drift': 99.9,
                        'hbond_count': 0,
                        'drift_nm': 9.9,
                        'contacts': 0,
                        'mw_kda': (len(seq) * 330) / 1000.0,
                        'rg_nm': 0.0,
                        'renal_risk': 'UNKNOWN',
                        'pk_suggestion': 'N/A',
                        'binding_energy_kcal': 0.0
                    })
                    st.session_state.docking_results.append(fail_data)

                st.session_state.docking_idx += 1
                st.rerun()

        elif st.session_state.top_10_candidates is not None and st.session_state.docking_idx >= len(st.session_state.top_10_candidates):
            st.session_state.screening_state = 'DONE'
            st.rerun()

    # Final Export
    if st.session_state.screening_state == 'DONE':
        st.success("Screening Completed")
        if st.session_state.docking_results:
            final_df = pd.DataFrame(st.session_state.docking_results)
            final_df, top5_idx = select_top_spr(final_df, top_n=5, w_struct_bonus=0.05, w_kmer_bonus=0.05)
            final_df['spr_selection'] = ""
            if top5_idx:
                final_df.loc[top5_idx, 'spr_selection'] = "TOP5_SPR"
                # Export TOP5 PDBs with rank-based names
                top5_pdb_dir = Path("results/final_screening_results/top5_pdbs")
                top5_pdb_dir.mkdir(parents=True, exist_ok=True)
                base_name = Path(protein_path).stem
                for rank, idx in enumerate(top5_idx, start=1):
                    cand_dir = Path("results/final_screening_results") / f"cand_{idx}"
                    src_pdb = cand_dir / "complex_md_final.pdb"
                    if src_pdb.exists():
                        dst_pdb = top5_pdb_dir / f"{base_name}_{rank}.pdb"
                        try:
                            shutil.copy2(src_pdb, dst_pdb)
                        except Exception as e:
                            logger.error(f"Failed to copy PDB for rank {rank}: {e}")
                # Remove non-Top5 candidate folders to save space
                try:
                    keep_ids = set(top5_idx)
                    for d in Path("results/final_screening_results").glob("cand_*"):
                        try:
                            cand_id = int(d.name.replace("cand_", ""))
                        except Exception:
                            cand_id = None
                        if cand_id is None or cand_id not in keep_ids:
                            shutil.rmtree(d, ignore_errors=True)
                except Exception as e:
                    logger.error(f"Failed to clean candidate folders: {e}")

            priority_cols = [
                'sequence', 'spr_selection', 'spr_score', 'diversity_struct_bonus', 'diversity_kmer_bonus',
                'binding_energy_kcal', 'rmsd_drift', 'hbond_count', 'md_status',
                'drift_nm', 'folding_ratio', 'contacts'
            ]
            display_cols = [c for c in priority_cols if c in final_df.columns] + [c for c in final_df.columns if c not in priority_cols]
            final_df = final_df[display_cols]

            if top5_idx:
                top5_df = final_df.loc[top5_idx]
                st.subheader("Best Aptamers (Top 5)")
                quick_cols = [c for c in ['sequence', 'spr_score', 'binding_energy_kcal', 'rmsd_drift', 'hbond_count', 'md_status'] if c in top5_df.columns]
                st.dataframe(top5_df[quick_cols], use_container_width=True)
                with st.expander("Top 5 Details (All Columns)"):
                    st.dataframe(top5_df, use_container_width=True)

            st.subheader("Final Screening Results")
            st.dataframe(final_df, use_container_width=True)

            output_dir = Path("results/final_screening_results")
            output_dir.mkdir(parents=True, exist_ok=True)
            csv_path = output_dir / "FINAL_DRUG_CANDIDATES_REPORT.csv"
            final_df.to_csv(csv_path, index=False)
            st.download_button("Download Report", final_df.to_csv(index=False), "final_report.csv", "text/csv")

        if st.button("Reset"):
            st.session_state.screening_state = 'IDLE'
            st.session_state.top_10_candidates = None
            st.session_state.docking_results = []
            st.session_state.docking_idx = 0
            st.rerun()

