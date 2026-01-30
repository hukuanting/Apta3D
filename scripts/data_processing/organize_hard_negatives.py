"""
organize_hard_negatives.py

Prepares Hard Negative data for the processing pipeline.
1. Reads data/finetune/hard_negatives.csv
2. Copies PDB files from nested folders to data/finetune/negatives_hard/raw_pdbs
3. Generates data/finetune/negatives_hard/negative_metadata.csv for the pipeline.
"""

import os
import shutil
import pandas as pd
from pathlib import Path
import logging

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(message)s')
logger = logging.getLogger(__name__)

def main():
    # Input paths
    source_csv = Path("data/finetune/negatives/hard_negatives.csv")
    # The PDBs are likely in data/finetune/negatives/hardest/{target_id}/{neg_id}.pdb
    # But let's rely on the 'pdb_path' column in the CSV if it's absolute or relative
    
    # Output paths
    base_dir = Path("data/finetune/negatives_hard")
    raw_dir = base_dir / "raw_pdbs"
    raw_dir.mkdir(parents=True, exist_ok=True)
    output_metadata = base_dir / "negative_metadata.csv"
    
    if not source_csv.exists():
        logger.error(f"Source CSV not found: {source_csv}")
        return

    df = pd.read_csv(source_csv)
    logger.info(f"Loaded {len(df)} hard negative entries.")
    
    pipeline_metadata = []
    processed_uniprots = set()
    
    for _, row in df.iterrows():
        neg_uniprot = row['negative_uniprot_id']
        target_uniprot = row['target_uniprot_id']
        
        # Construct path dynamically based on known structure
        # data/finetune/negatives/hardest/{target}/{neg}.pdb
        source_path = Path("data/finetune/negatives/hardest") / target_uniprot / f"{neg_uniprot}.pdb"
        
        # Determine unique filename
        filename = f"{neg_uniprot}.pdb"
        dest_path = raw_dir / filename
        
        # Check source existence
        if not source_path.exists():
            # Try to check if it's just in the csv path column correctly
            csv_path = Path(row['pdb_path'])
            if csv_path.exists():
                source_path = csv_path
            else:
                logger.warning(f"Source PDB not found: {source_path}")
                continue
            
        # Copy file if not exists
        if not dest_path.exists():
            shutil.copy(source_path, dest_path)
            
        # Add to metadata (Deduplicate by negative protein)
        if neg_uniprot not in processed_uniprots:
            pipeline_metadata.append({
                'sample_id': f"HARD_{neg_uniprot}",
                'protein_name': f"HardNeg_{neg_uniprot}",
                'uniprot_id': neg_uniprot,
                'description': f"Hard negative for {row['target_uniprot_id']} family",
                'pdb_path': str(dest_path),
                'type': 'hard_negative',
                # Mock columns for 00_create_metadata and pipeline compatibility
                'protein_pdb_path': str(dest_path),
                'protein_exists': True,
                'cif_filename': None
            })
            processed_uniprots.add(neg_uniprot)
            
    # Save Pipeline Metadata
    out_df = pd.DataFrame(pipeline_metadata)
    out_df.to_csv(output_metadata, index=False)
    logger.info(f"Copied PDBs and saved metadata to {output_metadata}")
    logger.info(f"Unique hard negative proteins: {len(out_df)}")

if __name__ == "__main__":
    main()
