
"""
00_create_metadata.py

建立 finetune 資料集的 metadata mapping。
將 AF3 CIF 檔案與 unified_aptamers CSV 資料建立對應關係。
特色：
1. 自動將 .cif 的 protein structure 映射到轉換後的 .pdb 檔案。
2. 驗證檔案存在性。

Output: data/finetune/processed/finetune_metadata_mapping.csv
"""

import os
import re
import argparse
import pandas as pd
from pathlib import Path
import logging

logging.basicConfig(level=logging.INFO, format='%(message)s')
logger = logging.getLogger(__name__)

def main():
    parser = argparse.ArgumentParser(description='Create finetune metadata mapping')
    parser.add_argument('--complex_dir', default='data/finetune/finetune_dataset_pass', help='Directory containing *_dna_complex.cif files')
    parser.add_argument('--protein_dir', default='data/finetune/protein_structures', help='Directory containing protein structures')
    parser.add_argument('--aptamer_csv', default='data/finetune/unified_aptamers_with_uniprot_verified_updated_v6.csv', help='Path to source aptamer CSV')
    parser.add_argument('--output_csv', default='data/finetune/processed/finetune_metadata_mapping.csv', help='Output mapping CSV path')
    
    args = parser.parse_args()

    # Paths
    complex_dir = Path(args.complex_dir)
    protein_dir = Path(args.protein_dir)
    aptamer_csv = args.aptamer_csv
    output_csv = Path(args.output_csv)
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    
    # 1. Load Aptamer CSV
    logger.info(f"Loading aptamer CSV: {aptamer_csv}")
    df_aptamer = pd.read_csv(aptamer_csv)
    
    # 2. Scan CIF files
    logger.info(f"Scanning CIF files in {complex_dir}")
    cif_files = list(complex_dir.glob('*_dna_complex.cif'))
    logger.info(f"Found {len(cif_files)} CIF files")
    
    mapping_data = []
    
    for cif_path in cif_files:
        filename = cif_path.name
        # Parse filename: {uniprot}_{index}_dna_complex.cif
        match = re.match(r'^([a-z0-9]+)_(\d+)_dna_complex\.cif$', filename, re.IGNORECASE)
        
        if not match:
            logger.warning(f"Skipping invalid filename: {filename}")
            continue
            
        uniprot_id = match.group(1).upper()
        row_index = int(match.group(2))
        
        # Validate index
        if row_index < 0 or row_index >= len(df_aptamer):
            logger.error(f"Index {row_index} out of bounds for {filename}")
            continue
            
        # Get CSV row
        row = df_aptamer.iloc[row_index]
        
        # Get data
        sequence = str(row.get('sequence', ''))
        kd_nm = row.get('kd_nm', '')
        structure_file = str(row.get('structure_file', ''))
        
        # Logic to find protein file, preferring PDB
        protein_exists = False
        final_protein_path = protein_dir / structure_file
        
        # 1. Direct match
        if (protein_dir / structure_file).exists():
             final_protein_path = protein_dir / structure_file
             protein_exists = True
             
        # 2. If it is CIF, check if PDB version exists
        if structure_file.lower().endswith('.cif'):
             pdb_name = Path(structure_file).with_suffix('.pdb').name
             if (protein_dir / pdb_name).exists():
                 final_protein_path = protein_dir / pdb_name
                 structure_file = pdb_name # Update mapping to point to PDB
                 protein_exists = True
                 
        # 3. Try prefixes (AF-, SMR-) with PDB extension
        if not protein_exists:
             prefixes = ['AF-', 'SMR-']
             base_name = structure_file
             # If it ends with cif, assume looking for pdb
             if base_name.lower().endswith('.cif'):
                 base_name = Path(base_name).with_suffix('.pdb').name
                 
             for prefix in prefixes:
                 candidate = protein_dir / f"{prefix}{base_name}"
                 if candidate.exists():
                     final_protein_path = candidate
                     structure_file = candidate.name
                     protein_exists = True
                     break
                     
        # 4. If still not found, try searching by UniProt ID directly (handle cases where CSV says Not Found)
        if not protein_exists:
             uniprot_candidates = [
                 f"{uniprot_id}.pdb", f"{uniprot_id}.cif",
                 f"AF-{uniprot_id}-F1-model_v4.pdb", f"AF-{uniprot_id}-F1-model_v4.cif",
                 f"AF-{uniprot_id}.pdb", f"AF-{uniprot_id}.cif",
                 f"SMR-{uniprot_id}.pdb", f"SMR-{uniprot_id}.cif",
                 f"{uniprot_id.lower()}.pdb", f"{uniprot_id.lower()}.cif"
             ]
             for cand_name in uniprot_candidates:
                 candidate = protein_dir / cand_name
                 if candidate.exists():
                     final_protein_path = candidate
                     structure_file = cand_name
                     protein_exists = True
                     break

        mapping_data.append({
            'sample_id': f"{uniprot_id}_{row_index}",
            'cif_filename': filename,
            # 'cif_path': str(cif_path), # Removed to avoid conflict with User's manual CSV format which lacked this
            'row_index': row_index,
            'uniprot_id': uniprot_id,
            'dna_sequence': sequence,
            'kd_nm': kd_nm,
            'structure_filename': structure_file,
            'protein_pdb_path': str(final_protein_path),
            'protein_exists': protein_exists
        })
        
    # 3. Save Mapping
    df_out = pd.DataFrame(mapping_data)
    
    # Reorder columns
    cols = ['sample_id', 'cif_filename', 'row_index', 'uniprot_id', 'dna_sequence', 'kd_nm', 'structure_filename', 'protein_pdb_path', 'protein_exists']
    
    if df_out.empty:
        logger.error("No mapping data found! Check if CIF files exist in the specified directory.")
        # Create empty DF with columns to avoid crash, but warn loudly
        df_out = pd.DataFrame(columns=cols)
    else:
        df_out = df_out[cols]
    
    df_out.to_csv(output_csv, index=False)
    logger.info(f"Saved mapping to {output_csv}")
    logger.info(f"Total mapped: {len(df_out)}")
    logger.info(f"Protein missing: {len(df_out[~df_out['protein_exists']])}")

if __name__ == '__main__':
    main()
