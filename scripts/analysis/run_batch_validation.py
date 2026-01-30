import pandas as pd
import subprocess
import os
from pathlib import Path

# --- Config ---
INPUT_CSV = "results/design_Thrombin_Directed/designed_aptamers_fold_thrombin_model_0_analyzed.csv"
OUTPUT_DIR = Path("results/final_candidates")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
DOCKING_SCRIPT = "scripts/docking/pipeline_openmm.py"

def run_batch():
    # 1. Load candidates
    print(f"Loading candidates from {INPUT_CSV}...")
    df = pd.read_csv(INPUT_CSV)
    
    # 2. Filter Elites
    if 'is_elite_candidate' not in df.columns:
        print("Error: Please run secondary structure analysis first.")
        return
        
    elites = df[df['is_elite_candidate'] == True].copy()
    print(f"Found {len(elites)} elite candidates for MD validation.")
    
    # We will limit to Top 5 for the first batch to avoid 24h+ runs
    top_n = elites.head(5)
    
    results = []
    
    for idx, row in top_n.iterrows():
        seq = row['sequence']
        print(f"\n>>> Validating Candidate {idx}: {seq[:20]}...")
        
        # We modify the docking script behavior or pass arguments
        # For simplicity, we can temporarily modify a config file or use env vars
        os.environ['TARGET_SEQUENCE'] = seq
        os.environ['RUN_ID'] = str(idx)
        
        try:
            # Run the MD pipeline
            # Note: We use a subprocess to ensure GPU memory is cleared after each run
            subprocess.run(["python", DOCKING_SCRIPT], check=True)
            
            # Record success (in real case, we would extract binding energy here)
            results.append({
                "index": idx,
                "sequence": seq,
                "status": "Success",
                "trajectory": f"data/docking_demo/complex_md_gpu_{idx}.pdb"
            })
            
            # Move result to final folder
            src = Path("data/docking_demo/complex_md_gpu.pdb")
            if src.exists():
                dest = OUTPUT_DIR / f"candidate_{idx}_md.pdb"
                src.replace(dest)
                print(f"  -> Saved trajectory to {dest}")
                
        except Exception as e:
            print(f"  -> Failed to validate candidate {idx}: {e}")
            results.append({"index": idx, "sequence": seq, "status": "Failed"})

    # 3. Save Summary
    summary_df = pd.DataFrame(results)
    summary_df.to_csv(OUTPUT_DIR / "md_validation_summary.csv", index=False)
    print(f"\nBatch validation complete. Results in {OUTPUT_DIR}")

if __name__ == "__main__":
    run_batch()
