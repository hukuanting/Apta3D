
"""
verify_interfaces.py

驗證 finetune interface extraction 的結果。
1. 檢查 metadata CSV 是否完整。
2. 檢查所有輸出的 PDB 檔案是否存在且格式正確。
3. 統計每個 PDB 的殘基數量。
"""

import pandas as pd
from pathlib import Path
from Bio.PDB import PDBParser
import logging
import random
from tqdm import tqdm

logging.basicConfig(level=logging.INFO, format='%(message)s')
logger = logging.getLogger(__name__)

def verify():
    output_dir = Path('data/finetune/processed/interfaces')
    metadata_csv = Path('data/finetune/processed/finetune_metadata.csv')
    
    if not metadata_csv.exists():
        logger.error(f"Metadata CSV not found: {metadata_csv}")
        return
        
    df = pd.read_csv(metadata_csv)
    logger.info(f"Loaded {len(df)} records from metadata.")
    
    # Check headers
    expected_cols = ['sample_id', 'uniprot_id', 'interface_pdb', 'dna_sequence', 'kd_nm', 'iptm']
    missing_cols = [c for c in expected_cols if c not in df.columns]
    if missing_cols:
         logger.warning(f"Missing columns: {missing_cols}")
    else:
         logger.info("Metadata columns verified.")
         
    parser = PDBParser(QUIET=True)
    valid_count = 0
    empty_count = 0
    error_count = 0
    
    residue_counts = []
    
    logger.info("Verifying PDB files...")
    for _, row in tqdm(df.iterrows(), total=len(df)):
        pdb_name = row['interface_pdb']
        if pd.isna(pdb_name) or not pdb_name:
            continue
            
        pdb_path = output_dir / pdb_name
        if not pdb_path.exists():
            logger.error(f"Missing PDB file: {pdb_path}")
            error_count += 1
            continue
            
        try:
            structure = parser.get_structure('chk', str(pdb_path))
            res_count = sum(1 for _ in structure.get_residues())
            residue_counts.append(res_count)
            
            if res_count == 0:
                logger.warning(f"Empty PDB (0 residues): {pdb_name}")
                empty_count += 1
            else:
                valid_count += 1
                
        except Exception as e:
            logger.error(f"Invalid PDB format {pdb_name}: {e}")
            error_count += 1
            
    logger.info("-" * 30)
    logger.info(f"Verification Summary:")
    logger.info(f"Total Expected: {len(df)}")
    logger.info(f"Valid PDBs: {valid_count}")
    logger.info(f"Empty PDBs: {empty_count}")
    logger.info(f"Missing/Errors: {error_count}")
    
    if valid_count > 0:
        avg_res = sum(residue_counts) / valid_count
        logger.info(f"Average Interface Residues: {avg_res:.1f}")
        logger.info(f"Min Residues: {min(residue_counts)}")
        logger.info(f"Max Residues: {max(residue_counts)}")
        
    logger.info("-" * 30)
    logger.info("Sample check passed." if error_count == 0 else "Issues found during verification.")

if __name__ == '__main__':
    verify()
