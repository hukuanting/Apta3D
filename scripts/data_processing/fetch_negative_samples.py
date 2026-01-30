"""
fetch_negative_samples.py

Downloads "High-Risk Negative" proteins from AlphaFold DB AND RCSB PDB.
Enhances diversity by including different conformational states of key proteins like HSA.

Sources:
- AlphaFold DB (v4/v6)
- RCSB PDB (Experimental structures)

Output:
- data/finetune/negatives/raw_pdbs/*.pdb
- data/finetune/negatives/negative_metadata.csv
"""

import os
import requests
import logging
import pandas as pd
from pathlib import Path
from tqdm import tqdm

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

# Enhanced Target List
NEGATIVE_TARGETS = [
    # --- HSA Diversity (The "Sticky" Protein) ---
    {'name': 'HSA_AF', 'id': 'P02768', 'source': 'AF', 'desc': 'HSA (AlphaFold Predicted)'},
    {'name': 'HSA_Apo', 'id': '1AO6', 'source': 'RCSB', 'desc': 'HSA (Apo form, Crystal Structure)'},
    {'name': 'HSA_Warfarin', 'id': '1H9Z', 'source': 'RCSB', 'desc': 'HSA complexed with Warfarin'},
    {'name': 'HSA_FattyAcid', 'id': '1GNJ', 'source': 'RCSB', 'desc': 'HSA complexed with Myristic Acid'},
    
    # --- Electrostatic Stickers ---
    {'name': 'Lysozyme_Human', 'id': '1LZ1', 'source': 'RCSB', 'desc': 'Human Lysozyme (High pI)'},
    {'name': 'Hemoglobin_AF', 'id': 'P69905', 'source': 'AF', 'desc': 'Hemoglobin Alpha (AF)'},
    
    # --- Plasma Abundance ---
    {'name': 'IgG1_Fc_AF', 'id': 'P01857', 'source': 'AF', 'desc': 'IgG1 Fc Region'},
    {'name': 'Transferrin_AF', 'id': 'P02787', 'source': 'AF', 'desc': 'Serotransferrin'},
    {'name': 'Fibrinogen_AF', 'id': 'P02671', 'source': 'AF', 'desc': 'Fibrinogen Alpha'},
]

AF_API_URL = "https://alphafold.ebi.ac.uk/api/prediction/{}"
RCSB_URL = "https://files.rcsb.org/download/{}.pdb"

def get_af_url(uniprot_id):
    """Query AlphaFold API."""
    try:
        res = requests.get(AF_API_URL.format(uniprot_id))
        if res.status_code != 200: return None
        data = res.json()
        if not data: return None
        return data[0]['pdbUrl']
    except Exception as e:
        logger.error(f"AF API Error {uniprot_id}: {e}")
        return None

def download_file(url, save_path):
    try:
        response = requests.get(url, stream=True)
        if response.status_code == 404:
            logger.error(f"404 Not Found: {url}")
            return False
        response.raise_for_status()
        
        with open(save_path, 'wb') as f:
            for chunk in response.iter_content(chunk_size=8192):
                f.write(chunk)
        return True
    except Exception as e:
        logger.error(f"Download failed {url}: {e}")
        return False

def main():
    base_dir = Path("data/finetune/negatives")
    raw_dir = base_dir / "raw_pdbs"
    raw_dir.mkdir(parents=True, exist_ok=True)
    
    metadata = []
    
    logger.info(f"Processing {len(NEGATIVE_TARGETS)} negative targets...")
    
    for target in tqdm(NEGATIVE_TARGETS):
        name = target['name']
        tid = target['id']
        source = target['source']
        
        filename = f"{name}_{source}_{tid}.pdb"
        save_path = raw_dir / filename
        
        # Determine URL
        url = None
        if source == 'AF':
            url = get_af_url(tid)
            if not url:
                # Fallback to hardcoded v4 if API fails? No, v4 is old.
                # Try v1, v2... if strictly needed, but API is safest.
                logger.warning(f"Could not get AF URL for {name}")
                continue
        elif source == 'RCSB':
            url = RCSB_URL.format(tid)
            
        # Download
        if save_path.exists():
            logger.info(f"Skipping {name}, exists.")
            success = True
        else:
            logger.info(f"Downloading {name} from {source}...")
            success = download_file(url, save_path)
            
        if success:
            metadata.append({
                'sample_id': f"NEG_{name}",
                'protein_name': name,
                'uniprot_id': tid if source == 'AF' else None,
                'pdb_id': tid if source == 'RCSB' else None,
                'description': target['desc'],
                'pdb_path': str(save_path),
                'source': source,
                'type': 'negative',
                # Mock columns for compatibility with pipeline scripts
                'protein_pdb_path': str(save_path),
                'protein_exists': True,
                'cif_filename': None
            })
            
    # Save Metadata
    if metadata:
        df = pd.DataFrame(metadata)
        csv_path = base_dir / "negative_metadata.csv"
        df.to_csv(csv_path, index=False)
        logger.info(f"Saved metadata to {csv_path}")
        logger.info(f"Successfully prepared {len(df)} negative samples.")
    else:
        logger.warning("No samples prepared.")

if __name__ == "__main__":
    main()