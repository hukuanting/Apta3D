import urllib.request
import urllib.error
import json
import ssl
import time
import pandas as pd
import os
from pathlib import Path

# Configuration
INPUT_CSV = r"data/finetune/unified_aptamers_with_uniprot_verified_updated_v6.csv"
OUTPUT_DIR = r"data/finetune/negatives/hardest"
METADATA_CSV = r"data/finetune/hard_negatives.csv"
NUM_NEGATIVES = 3

def get_protein_family(uniprot_id):
    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE
    
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}"
    try:
        with urllib.request.urlopen(url, context=ctx) as response:
            data = json.loads(response.read().decode())
            
            families = []
            if 'comments' in data:
                for comment in data['comments']:
                    if comment['commentType'] == 'SIMILARITY':
                        for text in comment['texts']:
                            val = text['value']
                            if "Belongs to the" in val:
                                family = val.replace("Belongs to the ", "").replace(".", "")
                                families.append(family)
            
            organism_id = data['organism']['taxonId']
            return families, organism_id
    except Exception as e:
        print(f"Error fetching metadata for {uniprot_id}: {e}")
        return [], None

def search_hard_negatives(family_name, organism_id, exclude_id, limit=5):
    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE
    
    # Try exact family match first
    query = f'family:"{family_name}" AND organism_id:{organism_id} AND NOT accession:{exclude_id} AND reviewed:true'
    encoded_query = urllib.parse.quote(query)
    url = f"https://rest.uniprot.org/uniprotkb/search?query={encoded_query}&size={limit}&format=json"
    
    try:
        with urllib.request.urlopen(url, context=ctx) as response:
            data = json.loads(response.read().decode())
            results = []
            for entry in data.get('results', []):
                acc = entry['primaryAccession']
                results.append(acc)
            return results
    except Exception as e:
        print(f"Error searching negatives for family {family_name}: {e}")
        return []

def download_alphafold_pdb(uniprot_id, output_path):
    # First, get the correct URL from AF API
    api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}"
    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE
    
    pdb_url = None
    try:
        with urllib.request.urlopen(api_url, context=ctx) as response:
            data = json.loads(response.read().decode())
            if isinstance(data, list) and len(data) > 0:
                # Look for pdbUrl
                pdb_url = data[0].get('pdbUrl')
    except Exception as e:
        print(f"Error fetching AF API for {uniprot_id}: {e}")
        return False

    if not pdb_url:
        print(f"No AlphaFold PDB URL found for {uniprot_id}")
        return False

    # Download the PDB
    try:
        with urllib.request.urlopen(pdb_url, context=ctx) as response:
            with open(output_path, 'wb') as f:
                f.write(response.read())
        return True
    except Exception as e:
        print(f"Error downloading PDB from {pdb_url}: {e}")
        return False

def main():
    if not os.path.exists(INPUT_CSV):
        print(f"Input CSV not found: {INPUT_CSV}")
        return

    try:
        df = pd.read_csv(INPUT_CSV)
    except Exception as e:
        print(f"Error reading CSV: {e}")
        # Fallback to reading with python CSV if pandas fails (unlikely)
        return

    unique_targets = df['uniprot_id'].dropna().unique()
    print(f"Found {len(unique_targets)} unique target UniProt IDs.")

    os.makedirs(OUTPUT_DIR, exist_ok=True)
    
    metadata = []
    
    # Load existing metadata if exists to avoid re-downloading
    if os.path.exists(METADATA_CSV):
        try:
            existing_df = pd.read_csv(METADATA_CSV)
            processed_targets = existing_df['target_uniprot_id'].unique()
            print(f"Skipping {len(processed_targets)} already processed targets.")
            # We filter targets, but careful not to duplicate logic
            unique_targets = [t for t in unique_targets if t not in processed_targets]
        except:
            pass

    for target_id in unique_targets:
        print(f"Processing {target_id}...")
        families, org_id = get_protein_family(target_id)
        
        if not families:
            print(f"No family info found for {target_id}. Skipping.")
            continue
            
        # Use first family
        fam = families[0]
        negatives = search_hard_negatives(fam, org_id, target_id, limit=NUM_NEGATIVES)
        
        if not negatives:
            print(f"No negatives found for {target_id} in family '{fam}'.")
            continue
            
        target_dir = os.path.join(OUTPUT_DIR, target_id)
        os.makedirs(target_dir, exist_ok=True)
        
        for neg_id in negatives:
            pdb_filename = f"{neg_id}.pdb"
            pdb_path = os.path.join(target_dir, pdb_filename)
            
            if os.path.exists(pdb_path):
                print(f"  {neg_id} already exists.")
                success = True
            else:
                print(f"  Downloading {neg_id}...")
                success = download_alphafold_pdb(neg_id, pdb_path)
                time.sleep(1) # Be nice to API
            
            if success:
                metadata.append({
                    'target_uniprot_id': target_id,
                    'negative_uniprot_id': neg_id,
                    'family': fam,
                    'pdb_path': pdb_path
                })
    
    # Save metadata
    if metadata:
        meta_df = pd.DataFrame(metadata)
        # Append to existing if specified, but here we just append new rows
        if os.path.exists(METADATA_CSV):
            meta_df.to_csv(METADATA_CSV, mode='a', header=False, index=False)
        else:
            meta_df.to_csv(METADATA_CSV, index=False)
        print(f"Saved metadata for {len(metadata)} new hard negatives to {METADATA_CSV}")
    else:
        print("No new data to save.")

if __name__ == "__main__":
    main()
