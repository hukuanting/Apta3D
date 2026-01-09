import pandas as pd
import requests
import time

def fetch_uniprot_id(target_name):
    """
    Search UniProt for a target name and return the best match ID.
    Prioritizes 'Human' if ambiguous, or just takes the top hit.
    """
    if not target_name or pd.isna(target_name):
        return None
        
    query = f"{target_name} AND organism_id:9606" # Priority to human?
    # Or just search name first. User example "Thrombin (Sigma), Human".
    # If we strictly limit to human we might miss others.
    # Safe bet: Search query as is, maybe add 'protein' keyword?
    
    # Clean target name for search
    clean_target = str(target_name).replace(" (Sigma)", "").strip()
    
    url = "https://rest.uniprot.org/uniprotkb/search"
    params = {
        "query": clean_target,
        "format": "json",
        "size": 1,
        "fields": "accession,protein_name,organism_name"
    }
    
    try:
        response = requests.get(url, params=params, timeout=10)
        if response.status_code == 200:
            results = response.json().get('results', [])
            if results:
                return results[0]['primaryAccession']
    except Exception as e:
        print(f"Error fetching {clean_target}: {e}")
        
    return None

def main():
    input_csv = 'data/finetune/unified_aptamers.csv'
    output_csv = 'data/finetune/unified_aptamers_with_uniprot.csv'
    
    try:
        df = pd.read_csv(input_csv)
    except FileNotFoundError:
        print("unified_aptamers.csv not found.")
        return

    print(f"Loaded {len(df)} rows.")
    
    # Identify rows missing UniProt ID
    missing_mask = df['uniprot_id'].isna() | (df['uniprot_id'] == '')
    to_fetch = df[missing_mask]
    
    print(f"Found {len(to_fetch)} targets missing UniProt ID.")
    
    # Iterate and fetch (maybe cache to avoid repetitive calls)
    cache = {}
    
    # Use ThreadPoolExecutor for parallel fetching
    from concurrent.futures import ThreadPoolExecutor, as_completed
    
    # Identify rows to fetch
    indices_to_fetch = []
    targets_to_fetch = []
    
    for idx, row in df.iterrows():
        if pd.isna(row['uniprot_id']) or row['uniprot_id'] == '':
            indices_to_fetch.append(idx)
            targets_to_fetch.append(row['target_name'])
            
    print(f"Starting parallel fetch for {len(targets_to_fetch)} items with 10 workers...")
    
    results = {}
    with ThreadPoolExecutor(max_workers=10) as executor:
        # submit all
        future_to_idx = {executor.submit(fetch_uniprot_id, target): idx 
                         for idx, target in zip(indices_to_fetch, targets_to_fetch)}
        
        counter = 0
        for future in as_completed(future_to_idx):
            idx = future_to_idx[future]
            target = df.at[idx, 'target_name']
            try:
                uid = future.result()
                if uid:
                    results[idx] = uid
            except Exception as e:
                print(f"Exc processing {target}: {e}")
            
            counter += 1
            if counter % 50 == 0:
                print(f"Progress: {counter}/{len(targets_to_fetch)}")
                
    # Update DataFrame
    updated_count = 0
    for idx, uid in results.items():
        df.at[idx, 'uniprot_id'] = uid
        updated_count += 1
        
    df.to_csv(output_csv, index=False, encoding='utf-8-sig')
    print(f"Updated {updated_count} entries. Saved to {output_csv}")

if __name__ == "__main__":
    main()
