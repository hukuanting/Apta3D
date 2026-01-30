import os
import sys
import pandas as pd
import argparse
import logging
from pathlib import Path
from tqdm import tqdm
import torch

# Add project root to sys.path to allow imports from scripts.finetune
project_root = Path(__file__).resolve().parents[2]
sys.path.append(str(project_root))

try:
    from scripts.finetune.d01_clean_proteins import clean_pdb
    from scripts.finetune.d02_minimize_proteins import minimize_pdb
    from scripts.finetune.d05_generate_esm2 import load_esm2_model, process_single_file
except ImportError:
    # Try alternate naming (some files had numbers like 01_clean_proteins.py)
    # The file listing showed 01_clean_proteins.py, but Python imports don't like starting with numbers easily
    # I will likely need to use importlib or rename, but let's try assuming the user might have renamed or I can just load via file path
    pass

import importlib.util

def load_module_from_path(module_name, file_path):
    spec = importlib.util.spec_from_file_location(module_name, file_path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module

# Load modules dynamically because they start with numbers
clean_mod = load_module_from_path("clean_proteins", project_root / "scripts/finetune/01_clean_proteins.py")
min_mod = load_module_from_path("minimize_proteins", project_root / "scripts/finetune/02_minimize_proteins.py")
esm_mod = load_module_from_path("generate_esm2", project_root / "scripts/finetune/05_generate_esm2.py")

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input_csv', default='data/finetune/hard_negatives.csv')
    parser.add_argument('--output_root', default='data/finetune/processed/negatives')
    parser.add_argument('--device', default='cuda' if torch.cuda.is_available() else 'cpu')
    args = parser.parse_args()

    df = pd.read_csv(args.input_csv)
    
    # Setup directories
    out_root = Path(args.output_root)
    clean_dir = out_root / "cleaned"
    min_dir = out_root / "minimized"
    esm_dir = out_root / "esm2"
    
    clean_dir.mkdir(parents=True, exist_ok=True)
    min_dir.mkdir(parents=True, exist_ok=True)
    esm_dir.mkdir(parents=True, exist_ok=True)

    # Load ESM2 model
    logger.info("Loading ESM2 model...")
    model, alphabet, batch_converter = esm_mod.load_esm2_model(device=args.device)
    # 150M model layer 30 (or check map in 05 script, default is usually 33 for 650M, 30 for 150M)
    # usage in 05 script: layer_map = {'esm2_t12_35M_UR50D': 12, 'esm2_t30_150M_UR50D': 30, 'esm2_t33_650M_UR50D': 33}
    repr_layer = 30 # Assuming 150M model as per 05 script default

    for _, row in tqdm(df.iterrows(), total=len(df), desc="Processing Hard Negatives"):
        target_id = row['negative_uniprot_id']
        input_pdb = Path(row['pdb_path'])
        
        if not input_pdb.exists():
            logger.warning(f"Input PDB not found: {input_pdb}")
            continue

        # Paths
        clean_path = clean_dir / f"{target_id}.pdb"
        min_path = min_dir / f"{target_id}_minimized.pdb"
        esm_path = esm_dir / f"{target_id}_esm2.pt"

        # 1. Clean
        if not clean_path.exists():
            success = clean_mod.clean_pdb(input_pdb, clean_path)
            if not success:
                logger.warning(f"Failed to clean {target_id}")
                continue
        
        # 2. Minimize
        if not min_path.exists():
            success = min_mod.minimize_pdb(clean_path, min_path)
            if not success:
                logger.warning(f"Failed to minimize {target_id}")
                continue

        # 3. ESM2
        if not esm_path.exists():
            # process_single_file(structure_file, output_dir, model, batch_converter, device, repr_layer, overlap, target_id=None)
            res = esm_mod.process_single_file(
                structure_file=min_path,
                output_dir=esm_dir,
                model=model,
                batch_converter=batch_converter,
                device=args.device,
                repr_layer=repr_layer,
                overlap=256,
                target_id=target_id
            )
            if res['status'] == 'error':
                logger.warning(f"Failed ESM2 for {target_id}: {res.get('error')}")

    logger.info("Processing complete.")

if __name__ == "__main__":
    main()
