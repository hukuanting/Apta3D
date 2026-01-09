
"""
convert_cif_to_pdb.py

將指定目錄下的所有 .cif 檔案轉換為 .pdb 格式。
這是為了統一 finetune pipeline 的輸入格式。
"""

import os
from pathlib import Path
from Bio.PDB import MMCIFParser, PDBIO, PDBParser
import logging
import argparse

logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')
logger = logging.getLogger(__name__)

def convert_cif_to_pdb(files, output_dir=None):
    parser = MMCIFParser(QUIET=True)
    io = PDBIO()
    
    converted_count = 0
    errors = 0
    
    for cif_file in files:
        cif_path = Path(cif_file)
        if not cif_path.exists():
            continue
            
        # Determine output path
        if output_dir:
            out_path = Path(output_dir) / f"{cif_path.stem}.pdb"
        else:
            out_path = cif_path.with_suffix('.pdb')
            
        if out_path.exists():
            # logger.info(f"Skipping {cif_path.name}, {out_path.name} already exists.")
            continue
            
        try:
            structure = parser.get_structure(cif_path.stem, str(cif_path))
            
            # Map multi-character chain IDs to single character if needed
            chain_map = {}
            char_pool = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"
            char_idx = 0
            
            for model in structure:
                for chain in model:
                    old_id = chain.id
                    if len(old_id) > 1:
                        if old_id not in chain_map:
                            if char_idx < len(char_pool):
                                new_id = char_pool[char_idx]
                                # Check if new_id is already used as a single-char ID
                                used_ids = {c.id for m in structure for c in m if len(c.id) == 1}
                                while new_id in used_ids and char_idx < len(char_pool) - 1:
                                    char_idx += 1
                                    new_id = char_pool[char_idx]
                                
                                chain_map[old_id] = new_id
                                char_idx += 1
                            else:
                                logger.error(f"Pool of single-character chain IDs exhausted for {cif_path.name}")
                                raise ValueError("Too many chains for PDB format")
                        
                        chain.id = chain_map[old_id]
                        logger.info(f"Remapped chain {old_id} -> {chain.id} in {cif_path.name}")

            io.set_structure(structure)
            io.save(str(out_path))
            logger.info(f"Converted: {cif_path.name} -> {out_path.name}")
            converted_count += 1
        except Exception as e:
            logger.error(f"Failed to convert {cif_path.name}: {e}")
            errors += 1
            
    logger.info(f"Conversion complete. Converted: {converted_count}, Errors: {errors}")

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--dir', required=True, help="Directory containing protein structures")
    args = parser.parse_args()
    
    target_dir = Path(args.dir)
    cif_files = list(target_dir.glob("*.cif"))
    
    if not cif_files:
        logger.info(f"No .cif files found in {target_dir}")
        return
        
    logger.info(f"Found {len(cif_files)} .cif files in {target_dir}")
    convert_cif_to_pdb(cif_files)

if __name__ == '__main__':
    main()
