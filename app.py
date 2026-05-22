import streamlit as st
import pandas as pd
import subprocess
import os
import sys
import shutil
import logging
import json
import time
import shlex
from pathlib import Path
import numpy as np

# --- Initialization ---
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

st.set_page_config(page_title="AptaGen-3D 智慧適體設計系統", layout="wide")

PROJECT_ROOT = Path(__file__).parent
TEMP_DIR = PROJECT_ROOT / "temp_ui_uploads"
TEMP_DIR.mkdir(exist_ok=True)

HD22_REFERENCE_SEQUENCE = "AGTCCGTGGTAGGGCAGGTTGGGGTGACT"
HD22_REFERENCE_RECEPTOR = TEMP_DIR / "thrombin.cif"
HD22_REFERENCE_COMPLEX = TEMP_DIR / "hd22_ans.cif"

# Add relevant paths to sys.path
if str(PROJECT_ROOT) not in sys.path:
    sys.path.append(str(PROJECT_ROOT))

# --- Helper Functions ---

def _format_command(command):
    if isinstance(command, (list, tuple)):
        return " ".join(shlex.quote(str(part)) for part in command)
    return str(command)


def run_command_live(command, title="Running...", cwd=None):
    """Run command and stream output to Streamlit with enhanced progress tracking and ENV patching."""
    st.subheader(title)
    
    # UI Elements for status
    status_text = st.empty()
    progress_bar = st.progress(0)
    
    # Expander for raw logs to keep UI clean
    with st.expander("詳細執行日誌 (Detailed Logs)", expanded=False):
        stdout_placeholder = st.empty()
    
    # --- ENV PATCHING FOR WINDOWS CONDA ---
    # Fix for error 3228369023 (0xC06D007F): Add Library/bin to PATH
    env = os.environ.copy()
    py_exe_path = Path(sys.executable)
    prefix = py_exe_path.parent
    if (prefix / "python.exe").exists():
        # Standard env structure
        paths_to_add = [
            str(prefix),
            str(prefix / "Scripts"),
            str(prefix / "Library" / "bin"),
            str(prefix / "Library" / "usr" / "bin"),
            str(prefix / "Library" / "mingw-w64" / "bin"),
            str(prefix / "bin"),
        ]
        # Prepend to existing PATH
        current_path = env.get("PATH", "")
        new_path = os.pathsep.join(paths_to_add + [current_path])
        env["PATH"] = new_path
        logger.info(f"Patched PATH for subprocess: {paths_to_add[2]}...")

    process = subprocess.Popen(
        command,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        bufsize=1,
        universal_newlines=True,
        shell=isinstance(command, str),
        cwd=cwd,
        env=env
    )
    
    output_log = []
    current_step = "準備中..."
    
    while True:
        output = process.stdout.readline()
        if output == '' and process.poll() is not None:
            break
            
        if output:
            line_str = output.strip()
            
            # Parse UI hooks
            if line_str.startswith("__STEP__"):
                current_step = line_str.replace("__STEP__", "")
                status_text.markdown(f"**目前步驟:** {current_step}")
            elif line_str.startswith("__PROGRESS__"):
                try:
                    parts = line_str.replace("__PROGRESS__", "").split("/")
                    current = int(parts[0])
                    total = int(parts[1])
                    progress_bar.progress(min(current / total, 1.0))
                except:
                    pass
            else:
                output_log.append(line_str)
                # Only update expander content to save context
                stdout_placeholder.code("\n".join(output_log[-20:]), language="bash")
                
                # Update status text if it's a design_pipeline log and not a step
                if "[design_pipeline" in line_str and not line_str.startswith("__"):
                    status_text.markdown(f"**目前步驟:** {current_step}\n\n`{line_str}`")
            
    # Final cleanup
    if process.returncode == 0:
        status_text.success(f"✅ 執行完成: {current_step}")
        progress_bar.progress(1.0)
    else:
        status_text.error(f"❌ 執行失敗 (Code {process.returncode})")
        
    return process.returncode

def save_uploaded_file(uploaded_file, prefix=""):
    if uploaded_file is not None:
        name = f"{prefix}{uploaded_file.name}" if prefix else uploaded_file.name
        file_path = TEMP_DIR / name
        with open(file_path, "wb") as f:
            f.write(uploaded_file.getbuffer())
        return str(file_path)
    return None

def extract_residues_from_pdb(pdb_path):
    """Simple parser to list chains and residues for selection."""
    try:
        residues = []
        with open(pdb_path, 'r') as f:
            for line in f:
                if line.startswith("ATOM") and line[12:16].strip() == "CA":
                    chain = line[21].strip() or "A"
                    res_seq = line[22:26].strip()
                    res_name = line[17:20].strip()
                    residues.append(f"{chain}:{res_seq} ({res_name})")
        return sorted(list(set(residues)))
    except:
        return []

# --- Session State ---
if 'design_results' not in st.session_state:
    st.session_state['design_results'] = None
if 'selected_sequences' not in st.session_state:
    st.session_state['selected_sequences'] = []
if 'last_protein_path' not in st.session_state:
    st.session_state['last_protein_path'] = None
if 'last_site_complex_path' not in st.session_state:
    st.session_state['last_site_complex_path'] = None

# --- Tab 1: Design (Inference) ---
def render_design_tab():
    st.header("1️⃣ 適體設計 (Design Phase)")
    
    col1, col2 = st.columns([1, 1])
    
    with col1:
        st.subheader("📂 檔案上傳")
        protein_file = st.file_uploader("目標蛋白質 (PDB/CIF)", type=['pdb', 'cif'])
        p_path = save_uploaded_file(protein_file) if protein_file else None
        if p_path:
            st.session_state['last_protein_path'] = p_path
        
        st.subheader("🎯 靶位選取策略 (Targeting Strategy)")
        strategy = st.radio("選擇位點定義方式", ["參考複合體 (Complex)", "手動輸入殘基 (Manual Residues)"], horizontal=True)
        
        complex_path = ""
        residue_keys = ""
        if strategy == "參考複合體 (Complex)":
            complex_file = st.file_uploader("上傳參考複合體 (CIF)", type=['cif'])
            complex_path = save_uploaded_file(complex_file) if complex_file else ""
            if complex_path:
                st.session_state['last_site_complex_path'] = complex_path
        else:
            if st.session_state['last_protein_path']:
                available_res = extract_residues_from_pdb(st.session_state['last_protein_path'])
                if available_res:
                    selected_res = st.multiselect("從蛋白質中選取殘基", available_res)
                    residue_keys = "; ".join([r.split()[0] for r in selected_res])
            
            residue_keys = st.text_area("或直接輸入殘基代碼 (例如 A:10; A:12; B:5)", value=residue_keys)
        
        st.info("模型權重設定")
        dual_tower_ckpt = st.file_uploader("雙塔模型權重 (.pt)", type=['pt'])
        generator_ckpt = st.file_uploader("生成器模型權重 (.pt) [選填]", type=['pt'])
        
    with col2:
        st.subheader("⚙️ 參數設定")
        candidate_mode = st.radio("生成模式", ["generator_only", "library_mutation"], index=0, horizontal=True)
        site_scope = st.radio("位點範圍", ["all", "single"], index=0, horizontal=True)
        
        c1, c2 = st.columns(2)
        with c1:
            num_generated = st.number_input("生成總數", 10, 2048, 256)
            top_k = st.number_input("保留前 K 個", 1, 100, 25)
        with c2:
            min_len = st.number_input("最小長度", 1, 100, 11)
            max_len = st.number_input("最大長度", 1, 200, 40)
            
        with st.expander("進階設計參數"):
            temp = st.slider("溫度 (Temperature)", 0.1, 2.0, 1.0)
            top_p = st.slider("Top-P", 0.0, 1.0, 0.9)
            gen_step = st.number_input("長度步長 (Generator Step)", 1, 10, 1)
            dev_weight = st.slider("開發適應性權重 (Developability)", 0.0, 1.0, 0.0)
            device = st.selectbox("運算設備", ["auto", "cuda", "cpu"])

    if st.button("🚀 開始設計 (Run Design Pipeline)", type="primary"):
        if not protein_file or not dual_tower_ckpt:
            st.error("請提供必要的蛋白質與模型檔案！")
            return
        
        if strategy == "參考複合體 (Complex)" and not complex_path:
            st.error("請提供參考複合體檔案！")
            return
        if strategy == "手動輸入殘基 (Manual Residues)" and not residue_keys.strip():
            st.error("請輸入目標殘基代碼！")
            return

        dt_path = save_uploaded_file(dual_tower_ckpt, prefix="dt_")
        g_path = save_uploaded_file(generator_ckpt, prefix="gen_") if generator_ckpt else ""

        out_dir = PROJECT_ROOT / "results" / "ui_design"
        out_dir.mkdir(parents=True, exist_ok=True)

        cmd = [
            sys.executable, "-m", "scripts.modeling.inference.design_pipeline",
            "--checkpoint_path", dt_path,
            "--pure_path", st.session_state['last_protein_path'],
            "--output_dir", str(out_dir),
            "--candidate_mode", candidate_mode,
            "--site_scope", site_scope,
            "--num_generated_candidates", str(num_generated),
            "--top_k", str(top_k),
            "--target_min_len", str(min_len),
            "--target_max_len", str(max_len),
            "--generator_length_step", str(gen_step),
            "--developability_weight", str(dev_weight),
            "--device", device
        ]
        
        if strategy == "參考複合體 (Complex)":
            cmd += ["--complex_path", complex_path]
        else:
            # design_pipeline requires --complex_path but we can pass pure_path if we use --residue_keys
            cmd += ["--complex_path", st.session_state['last_protein_path']]
            cmd += ["--residue_keys", residue_keys]

        if g_path:
            cmd += ["--generator_ckpt", g_path]

        st.text("Executing:")
        st.code(_format_command(cmd))
        
        ret = run_command_live(cmd, "Inference Pipeline in Progress...")
        
        if ret == 0:
            st.success("設計完成！")
            summary_file = out_dir / "design_summary.json"
            if summary_file.exists():
                with open(summary_file, 'r') as f:
                    summary = json.load(f)
                st.json(summary)
            # Find the result CSV (Search recursively to handle ALL_SITES or per-site folders)
            all_csvs = list(out_dir.glob("**/*.csv"))

            # Prioritize the "top candidates all sites" if it exists
            target_csv = None
            all_sites_csv = out_dir / "ALL_SITES" / "top_candidates_all_sites.csv"

            if all_sites_csv.exists():
                target_csv = all_sites_csv
            elif all_csvs:
                # Fallback: look for any file with 'top' or 'ranked' in name
                for f in all_csvs:
                    if "top" in f.name.lower() or "ranked" in f.name.lower():
                        target_csv = f
                        break
                # Last fallback: just take the first one
                if not target_csv:
                    target_csv = all_csvs[0]

            if target_csv:
                st.info(f"成功加載結果: {target_csv.relative_to(PROJECT_ROOT)}")
                df = pd.read_csv(target_csv)
                # Ensure it's not empty
                if not df.empty:
                    st.session_state['design_results'] = df
                    st.dataframe(df.head(100)) # Show preview
                else:
                    st.warning("輸出的 CSV 檔案是空的。")
            else:
                st.warning("找不到有效的輸出 CSV 檔案。")


# --- Tab 2: ADMET Screening ---
def render_admet_tab():
    st.header("2️⃣ ADMET 篩選 (ADMET Screening)")
    
    if st.session_state['design_results'] is None:
        st.warning("請先在第一頁完成設計，或上傳候選序列 CSV。")
        uploaded_csv = st.file_uploader("上傳候選序列 (CSV)", type=['csv'])
        if uploaded_csv:
            st.session_state['design_results'] = pd.read_csv(uploaded_csv)
    
    if st.session_state['design_results'] is not None:
        df = st.session_state['design_results']
        st.write(f"目前有 {len(df)} 條候選序列")
        
        st.info("💡 **物理模擬說明**: 本系統使用基於 ODE 的 PBPK 模型。劑量、體重與模擬時長將驅動全身體內藥物動力學計算。")

        col1, col2 = st.columns(2)
        with col1:
            st.subheader("🧪 修飾設定 (Modifications)")
            mods = st.multiselect("選擇化學修飾 (選取多個將同時應用)", 
                                  ["peg", "fluoro_2", "lna", "ps", "ome", "galnac", "cholesterol"],
                                  default=["ps"])
            
        with col2:
            st.subheader("⚖️ 藥物動力學參數")
            dose = st.number_input("劑量 (mg)", 0.1, 1000.0, 10.0, help="Initial IV dose for PBPK system")
            weight = st.number_input("體重 (kg)", 10.0, 200.0, 71.0, help="Standard human physiological scale")
            t_max = st.slider("模擬時長 (h)", 0.5, 72.0, 1.0, help="Total simulation time")

        if st.button("📊 執行全器官分布模擬 (PBPK Simulation)", type="primary"):
            st.info("正在準備數據並啟動 ODE Solver...")
            
            # Prepare input CSV
            admet_df = df.head(15).copy() 
            if "sequence_id" not in admet_df.columns:
                admet_df["sequence_id"] = [f"APT_{i:02d}" for i in range(len(admet_df))]
            
            # Clear previous results
            admet_out = PROJECT_ROOT / "results" / "ui_admet"
            if admet_out.exists():
                shutil.rmtree(admet_out)
            admet_out.mkdir(parents=True, exist_ok=True)

            # Apply all selected modifications
            for m in ["peg", "fluoro_2", "lna", "ps", "ome", "galnac", "cholesterol"]:
                admet_df[m] = "yes" if m in mods else "no"
            
            admet_input = TEMP_DIR / "admet_input.csv"
            admet_df.to_csv(admet_input, index=False)
            
            # Call aptamerpk
            cmd = [
                sys.executable, "aptamerpk.py",
                "--input", str(admet_input),
                "--output", str(admet_out),
                "--dose", str(dose),
                "--t_max", str(t_max)
            ]
            
            st.code(_format_command(cmd))
            ret = run_command_live(cmd, "PBPK Simulation (ODE Solver)...", cwd=str(PROJECT_ROOT / "admet"))
            
            if ret == 0:
                st.success("模擬完成")
                
                # Show Matrix (All organs)
                cm_path = admet_out / "organ_auc_confusion_matrix.png"
                if cm_path.exists():
                    st.subheader("全器官分布矩陣 (Organ Distribution Matrix)")
                    st.image(str(cm_path), use_container_width=True)
                
                # Show Ranking
                ranking_path = admet_out / "ranked_candidates.csv"
                if ranking_path.exists():
                    rdf = pd.read_csv(ranking_path)
                    st.subheader("候選適體排名")
                    st.dataframe(rdf)

# --- Tab 3: Stability & Binding ---
def render_analysis_tab():
    st.header("3️⃣ 結合穩定性分析 (Docking & MD)")
    
    # --- Reference Run Section ---
    with st.expander("⚡ 快速參考測試 (Reference Run: Thrombin + HD22)", expanded=False):
        st.write("這將使用標準 Thrombin 結構與 HD22 序列進行結合穩定性基準測試。")
        ref_seq = "AGTCCGTGGTAGGGCAGGTTGGGGTGACT"
        st.code(f"Sequence: {ref_seq}")
        
        if st.button("跑 Reference (HD22 Bench)"):
            out_dir = PROJECT_ROOT / "results" / "ui_analysis" / "reference_hd22"
            out_dir.mkdir(parents=True, exist_ok=True)
            
            p_path = st.session_state.get('last_protein_path')
            if not p_path:
                # Fallback search for any cif/pdb in temp
                fallback = list(TEMP_DIR.glob("*.cif")) + list(TEMP_DIR.glob("*.pdb"))
                if fallback: p_path = str(fallback[0])

            if not p_path:
                st.error("請先在第一頁上傳蛋白質結構 (thrombin.cif)！")
            else:
                cmd = [
                    sys.executable, "scripts/docking/parameterized_docking.py",
                    "--receptor", str(p_path),
                    "--sequence", ref_seq,
                    "--output_dir", str(out_dir),
                    "--steps", "100000"
                ]
                run_command_live(cmd, "Running Reference Simulation...")
                
                res_file = out_dir / "sim_stats.json"
                if res_file.exists():
                    with open(res_file, 'r') as f:
                        stats = json.load(f)
                    st.success("✅ Reference 基準測試完成")
                    m_cols = st.columns(3)
                    m_cols[0].metric("Binding Energy", f"{stats.get('binding_energy_kcal', 0):.2f} kcal/mol")
                    m_cols[1].metric("H-Bonds", int(stats.get('hbond_count', 0)))
                    m_cols[2].metric("Close Contacts", int(stats.get('contacts', 0)))

    st.divider()

    if st.session_state['design_results'] is None:
        st.warning("請先在第一頁完成設計，或上傳結果 CSV。")
        return

    df = st.session_state['design_results']
    if 'sequence' not in df.columns:
        st.error("目前的數據表中找不到 'sequence' 欄位。")
        return

    st.subheader("🔍 選擇序列進行深入分析")
    # Show sequence preview in multiselect
    options = {i: f"ID {i}: {seq[:30]}..." for i, seq in enumerate(df['sequence'])}
    selected_idx = st.multiselect("選擇序列 (建議選取前 3-5 名)", options.keys(), format_func=lambda x: options[x], max_selections=5)
    
    if selected_idx:
        selected_df = df.loc[selected_idx]
        st.dataframe(selected_df)
        
        col1, col2 = st.columns(2)
        with col1:
            tether = st.selectbox("固定模式 (Tether)", ["none", "5prime", "3prime"])
            salt = st.slider("鹽濃度 (M)", 0.01, 0.5, 0.15)
        with col2:
            steps = st.select_slider("模擬步數", options=[10000, 50000, 100000, 250000, 500000], value=100000)
            
        if st.button("🧪 開始候選序列分析", type="primary"):
            for idx, row in selected_df.iterrows():
                st.divider()
                st.subheader(f"分析序列 {idx}")
                st.write(f"Sequence: `{row['sequence']}`")
                
                out_dir = PROJECT_ROOT / "results" / "ui_analysis" / f"cand_{idx}"
                out_dir.mkdir(parents=True, exist_ok=True)
                
                p_path = st.session_state.get('last_protein_path')
                if not p_path:
                    st.error("找不到蛋白質結構檔案，請在第一頁重新上傳。")
                    break
                
                cmd = [
                    sys.executable, "scripts/docking/parameterized_docking.py",
                    "--receptor", str(p_path),
                    "--sequence", row['sequence'],
                    "--output_dir", str(out_dir),
                    "--tether_mode", tether,
                    "--steps", str(steps),
                    "--salt_molar", str(salt)
                ]
                
                run_command_live(cmd, f"Simulating Candidate {idx}...")
                
                # Show results summary if available
                res_file = out_dir / "sim_stats.json"
                if res_file.exists():
                    with open(res_file, 'r') as f:
                        stats = json.load(f)
                    
                    st.info(f"💡 候選序列 {idx} 模擬結果摘要:")
                    res_cols = st.columns(3)
                    res_cols[0].metric("Binding Energy", f"{stats.get('binding_energy_kcal', 0):.2f} kcal/mol")
                    res_cols[1].metric("H-Bonds", int(stats.get('hbond_count', 0)))
                    res_cols[2].metric("Close Contacts", int(stats.get('contacts', 0)))
                    
                    if stats.get("top_contact_residues"):
                        with st.expander("查看接觸殘基 (Top Contact Residues)"):
                            st.table(pd.DataFrame(stats["top_contact_residues"]))
                else:
                    st.error(f"分析失敗，找不到 {res_file.name}")

# --- Main App ---
tabs = st.tabs(["🧬 設計 (Design)", "💊 篩選 (ADMET)", "🔬 驗證 (Analysis)"])

with tabs[0]:
    render_design_tab()
with tabs[1]:
    render_admet_tab()
with tabs[2]:
    render_analysis_tab()
