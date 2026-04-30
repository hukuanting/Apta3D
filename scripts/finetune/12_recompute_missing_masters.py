
"""
12_recompute_missing_masters.py - Emergency Fix for Missing Master Graphs

1. Identify proteins for the 46 missing samples.
2. Force-recompute Master Graph (Physics + ESM-2) for these proteins.
3. Run Gap Filling immediately after.
"""

import os
import sys
import pandas as pd
import torch
import shutil
import logging
from pathlib import Path
from tqdm import tqdm
from Bio.PDB import PDBParser

# Setup Logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

# Add path
PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.append(str(PROJECT_ROOT / 'scripts' / 'feature_extraction'))
sys.path.append(str(PROJECT_ROOT / 'scripts' / 'finetune'))

# Hack to allow importing from numbered scripts
import importlib.util
spec10 = importlib.util.spec_from_file_location("rigorous_negative_pipeline_10", str(PROJECT_ROOT / "scripts/finetune/10_rigorous_negative_pipeline.py"))
mod10 = importlib.util.module_from_spec(spec10)
sys.modules["rigorous_negative_pipeline_10"] = mod10
spec10.loader.exec_module(mod10)

# Import from Pipeline 10
from rigorous_negative_pipeline_10 import process_protein_master_graph, run_fpocket
from generate_esm_embeddings import load_esm2_model

def main():
    # Paths
    pos_dir = Path("data/finetune/processed/final_graphs")
    hard_dir = Path("data/finetune/negatives/hard_negatives_v3/final_graphs")
    output_root = Path("data/finetune/negatives/hard_negatives_v3")
    queue_csv = Path("data/finetune/processed/negative_mining_queue.csv")
    
    # 1. Identify Missing Samples
    pos_files = list(pos_dir.glob("*.pt"))
    pos_ids = set([f.stem.replace("_interface", "") for f in pos_files])
    hard_files = list(hard_dir.glob("*.pt"))
    hard_ids = set([f.stem.split("_neg_")[0] for f in hard_files])
    
    missing_ids = pos_ids - hard_ids
    logger.info(f"Targets to fix: {len(missing_ids)} samples.")
    
    if not missing_ids:
        logger.info("Nothing to fix.")
        return

    # 2. Get unique proteins to recompute
    df = pd.read_csv(queue_csv)
    # Filter df for missing IDs
    missing_df = df[df['sample_id'].isin(missing_ids)]
    unique_prots = missing_df['protein_path'].unique()
    
    logger.info(f"Recomputing Master Graphs for {len(unique_prots)} proteins...")
    
    # Load ESM once
    device = 'cuda' if torch.cuda.is_available() else 'cpu'
    model, alphabet, batch_converter = load_esm2_model('esm2_t30_150M_UR50D', device=device)
    esm_info = (model, batch_converter, device)
    
    # 3. Recompute Loop
    for prot_path in tqdm(unique_prots, desc="Recomputing Masters"):
        if not Path(prot_path).exists():
            logger.error(f"Protein file not found: {prot_path}")
            continue
            
        try:
            # Force recompute master graph
            process_protein_master_graph(prot_path, output_root, esm_info)
            # Ensure fpocket is run too (needed for gap filling strategy A)
            run_fpocket(prot_path, output_root / "fpocket_runs")
        except Exception as e:
            logger.error(f"Failed to process {prot_path}: {e}")

    logger.info("Master Graph recomputation finished. Starting Gap Filling...")
    
    # 4. Trigger Gap Filling
    # We import the main function from script 11 (renamed temporarily or accessed directly)
    # Since we can't easily import a script with numbers, let's just run it as subprocess
    # or rely on the user to run it. But let's try to run it here.
    
    # Actually, the import above might fail due to filename. 
    # Let's just run script 11 via command line.
    subprocess.run(["conda", "run", "-n", "aptagen3d", "python", "scripts/finetune/11_gap_filling_negatives.py"], check=True)

if __name__ == "__main__":
    # Hack to allow importing from numbered scripts
    import importlib.util
    
    # Import script 10 dynamically
    spec10 = importlib.util.spec_from_file_location("rigorous_negative_pipeline_10", "scripts/finetune/10_rigorous_negative_pipeline.py")
    mod10 = importlib.util.module_from_spec(spec10)
    sys.modules["rigorous_negative_pipeline_10"] = mod10
    spec10.loader.exec_module(mod10)
    
    main()
