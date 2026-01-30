"""
extract_full_protein_interface.py

Instead of using fpocket, this script treats the ENTIRE protein surface 
as a negative interface. This ensures the aptamer is penalized for 
binding anywhere on the target off-target protein.
"""

import shutil
from pathlib import Path
import logging

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

def main():
    input_dir = Path("data/finetune/negatives/processed/minimized")
    output_dir = Path("data/finetune/negatives/processed/interfaces")
    output_dir.mkdir(parents=True, exist_ok=True)
    
    pdb_files = list(input_dir.glob("*_minimized.pdb"))
    logger.info(f"Preparing {len(pdb_files)} full protein interfaces...")
    
    for pdb_f in pdb_files:
        # Standardize naming: {name}_interface.pdb
        # e.g., HSA_AF_AF_P02768_minimized.pdb -> HSA_AF_AF_P02768_interface.pdb
        base_name = pdb_f.stem.replace("_minimized", "")
        save_path = output_dir / f"{base_name}_interface.pdb"
        
        # We simply copy the full protein PDB
        shutil.copy(pdb_f, save_path)
        logger.info(f"Created interface: {save_path.name}")

if __name__ == "__main__":
    main()
