import pandas as pd
import requests
import os
import time

STRUCTURE_DIR = 'data/finetune/structures'
os.makedirs(STRUCTURE_DIR, exist_ok=True)

def download_file(url, save_path):
    try:
        response = requests.get(url, stream=True, timeout=30)
        if response.status_code == 200:
            with open(save_path, 'wb') as f:
                for chunk in response.iter_content(chunk_size=8192):
                    f.write(chunk)
            return True
    except Exception as e:
        print(f"Failed download from {url}: {e}")
    return False

def get_experimental_pdb(uniprot_id):
    # Query RCSB PDB for best structure (simplification: take first high res or just any)
    # Using RCSB Search API is complex.
    # Alternative: Use "best structures" API from somewhere or just try to fetch predicted if exp fails?
    # Or just use AlphaFold for all?
    # User said: "I will find 3D structure according to UniProt ID".
    # Implementation plan said: Experimental > AlphaFold.
    
    # Try fetching mapping from UniProt to PDB
    # Or use EBI PDBe API
    url = f"https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{uniprot_id}"
    try:
        r = requests.get(url, timeout=10)
        if r.status_code == 200:
            data = r.json()
            if uniprot_id in data:
                # Get list of PDBs, sort by resolution or coverage
                pdbs = data[uniprot_id]
                # Sort by coverage descending, then resolution ascending
                pdbs.sort(key=lambda x: (-x.get('coverage', 0), x.get('resolution', 99) or 99))
                if pdbs:
                    best_pdb = pdbs[0]['pdb_id']
                    return best_pdb
    except Exception as e:
        print(f"Error fetching PDB mapping for {uniprot_id}: {e}")
    return None

def main():
    input_csv = 'data/finetune/unified_aptamers_with_uniprot.csv'
    output_csv = 'data/finetune/unified_aptamers_with_structures.csv'
    
    if not os.path.exists(input_csv):
        print(f"{input_csv} not found. Please run fetch_uniprot_ids.py first.")
        return

    df = pd.read_csv(input_csv)
    
    # Check if 'pdb_filename' exists
    if 'pdb_filename' not in df.columns:
        df['pdb_filename'] = None
    
    for idx, row in df.iterrows():
        uid = row.get('uniprot_id')
        if pd.isna(uid) or row['pdb_filename']:
            continue
            
        print(f"Processing {uid} ({row['target_name']})...")
        
        # 1. Try Experimental PDB
        pdb_id = get_experimental_pdb(uid)
        local_path = None
        
        if pdb_id:
            print(f"  Found Experimental PDB: {pdb_id}")
            # Download PDB
            pdb_url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
            file_name = f"{pdb_id}.pdb"
            save_path = os.path.join(STRUCTURE_DIR, file_name)
            
            if os.path.exists(save_path):
                local_path = file_name
            else:
                if download_file(pdb_url, save_path):
                    local_path = file_name
                    print("  Downloaded PDB.")
                else:
                    print("  Failed to download PDB.")
        
        # 2. If no PDB, try AlphaFold
        if not local_path:
            print("  Checking AlphaFold...")
            af_url = f"https://alphafold.ebi.ac.uk/files/AF-{uid}-F1-model_v4.pdb"
            file_name = f"AF-{uid}.pdb"
            save_path = os.path.join(STRUCTURE_DIR, file_name)
            
            if os.path.exists(save_path):
                local_path = file_name
            else:
                if download_file(af_url, save_path):
                    local_path = file_name
                    print("  Downloaded AlphaFold.")
                else:
                    print("  No AlphaFold structure found.")
        
        if local_path:
            df.at[idx, 'pdb_filename'] = local_path
            # Optional: Save intermediate progress periodically?
            
    df.to_csv(output_csv, index=False)
    print(f"Done. Saved to {output_csv}")

if __name__ == "__main__":
    main()
