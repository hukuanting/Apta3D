
import pandas as pd
import os
from pathlib import Path

def main():
    root = Path(".")
    mapping_csv = root / "data/finetune/processed/finetune_metadata_mapping.csv"
    minimized_dir = root / "data/finetune/processed/minimized_proteins"
    complex_dir = root / "data/finetune/processed/complexes"
    
    df = pd.read_csv(mapping_csv)
    results = []
    interface_dir = root / "data/finetune/processed/interface_fragments"
    
    for _, row in df.iterrows():
        sample_id = row['sample_id']
        uniprot_id = row['uniprot_id']
        
        struct_file = str(row['structure_filename']) if pd.notna(row['structure_filename']) else ""
        orig_pdb_name = Path(struct_file).stem if struct_file else "UNKNOWN"
        
        interface_pdb = interface_dir / f"{sample_id}_interface.pdb"
        
        # 1. Try minimized version
        min_path = minimized_dir / f"{orig_pdb_name}_minimized.pdb"
        
        record = {
            'sample_id': sample_id,
            'uniprot_id': uniprot_id,
            'interface_pdb': str(interface_pdb) if interface_pdb.exists() else 'MISSING',
            'protein_path': 'MISSING',
            'type': 'missing'
        }
        
        if min_path.exists():
            record['protein_path'] = str(min_path)
            record['type'] = 'minimized'
        else:
            complex_path = complex_dir / f"{sample_id}_complex.pdb"
            if complex_path.exists():
                record['protein_path'] = str(complex_path)
                record['type'] = 'complex_fallback'
        
        results.append(record)
                
    out_df = pd.DataFrame(results)
    out_df.to_csv("data/finetune/processed/negative_mining_queue.csv", index=False)
    print(out_df['type'].value_counts())
    print("Queue saved to data/finetune/processed/negative_mining_queue.csv")

if __name__ == "__main__":
    main()
