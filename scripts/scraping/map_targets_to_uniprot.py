"""
Map protein target names to UniProt IDs for fine-tuning dataset (Improved).

This script:
1. Loads integrated_aptamer_dataset.csv
2. Normalizes target names (removes noise like "Human", "Recombinant")
3. Uses a large internal dictionary for common aptamer targets
4. Queries UniProt API for remaining unknowns
5. Saves results
"""

import pandas as pd
import requests
import time
import re
from pathlib import Path
import logging
import json

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

# Expanded manual mappings based on analysis
KNOWN_MAPPINGS = {
    # Expanded Proteins
    "hiv-1 rev": "P04618", "rev protein": "P04618",
    "fxa": "P00742", "factor xa": "P00742",
    "fixa": "P00740", "factor ixa": "P00740",
    "upa": "P00749", "urokinase": "P00749",
    "pai-1": "P05121",
    "c-met": "P08581", "hgfr": "P08581",
    "her2": "P04626", "erbb2": "P04626",
    "her3": "P21860", "erbb3": "P21860",
    "nucleolin": "P19338",
    "tenascin-c": "P24821", "tn-c": "P24821",
    "mucin 1": "P15941", "muc1": "P15941", 
    "epcam": "P16422", "cd326": "P16422",
    "psma": "Q04609", "folh1": "Q04609",
    "interleukin-17a": "Q16552", "il-17a": "Q16552",
    "interleukin-6": "P05231", "il-6": "P05231",
    "interleukin-8": "P10145", "il-8": "P10145",
    "interleukin-10": "P22301", "il-10": "P22301",
    "interleukin-2 rb": "P14784", "il-2rb": "P14784",    
    "interleukin-2 ra": "P01589", "il-2ra": "P01589", "cd25": "P01589",
    "ifn-gamma": "P01579", "interferon-gamma": "P01579",
    "bfgf": "P09038", "basic fibroblast growth factor": "P09038",
    "vegf": "P15692", "vegf165": "P15692",
    "pdgf-bb": "P01127", "pdgf": "P01127",
    "tgf-beta": "P01137",
    "thrombin": "P00734", "alpha-thrombin": "P00734",
    "prothrombin": "P00734",
    "factor ix": "P00740",
    "factor x": "P00742",
    "prekallikrein": "P03952", "kallikrein": "P03952",
    "bace1": "P56817", "beta-secretase 1": "P56817",
    "prion": "P04156", "prp": "P04156",
    "ang2": "O15123", "angiopoietin-2": "O15123",
    "lysozyme": "P00698", 
    "lactoferrin": "P02788",
    "transferrin": "P02787", "transferrin receptor": "P02786", "cd71": "P02786",
    "albumin": "P02768", "human serum albumin": "P02768", "hsa": "P02768",
    "insulin": "P01308", "insulin receptor": "P06213",
    "caspase-3": "P42574",
    "alpha-synuclein": "P37840",
    
    # Virus
    "sars-cov-2 spike": "P0DTC2", "rbd": "P0DTC2",
    "sars-cov-2 n": "P0DTC9", "nucleocapsid": "P0DTC9",
    "hiv-1 gp120": "P04578", "gp120": "P04578",
    "hiv-1 rt": "P03366", "reverse transcriptase": "P03366",
    "hiv-1 tat": "P04608", "tat protein": "P04608",
    "hiv-1 integrase": "P12497", "integrase": "P12497",
    "hcv ns3": "P26662", 
    "hcv ns5b": "Q9WMX2",
    "influenza ha": "P03437", "hemagglutinin": "P03437",
    
    # IGNORE - Small Molecules / Cells / Bacteria (Non-Protein Targets)
    "atp": "IGNORE", "adenosine triphosphate": "IGNORE",
    "gtp": "IGNORE", "guanosine triphosphate": "IGNORE",
    "camp": "IGNORE",
    "ampicillin": "IGNORE",
    "kanamycin": "IGNORE",
    "chloramphenicol": "IGNORE", "cam": "IGNORE",
    "tetracycline": "IGNORE", "tet": "IGNORE",
    "doxycycline": "IGNORE",
    "tobramycin": "IGNORE",
    "cocaine": "IGNORE",
    "dopamine": "IGNORE",
    "estradiol": "IGNORE", "e2": "IGNORE",
    "cortisol": "IGNORE",
    "ibuprofen": "IGNORE",
    "ochratoxin": "IGNORE", "ota": "IGNORE",
    "aflatoxin": "IGNORE",
    "bisphenol": "IGNORE", "bpa": "IGNORE",
    "melamine": "IGNORE",
    "theophylline": "IGNORE",
    "arginine": "IGNORE",
    "tyrosine": "IGNORE",
    "tryptophan": "IGNORE",
    "e. coli": "IGNORE", "escherichia coli": "IGNORE",
    "salmonella": "IGNORE",
    "staphylococcus": "IGNORE", "s. aureus": "IGNORE",
    "listeria": "IGNORE",
    "cell line": "IGNORE", "cells": "IGNORE",
    "hepg2": "IGNORE", "hela": "IGNORE", "mcf-7": "IGNORE",
    "mitochondria": "IGNORE", "spores": "IGNORE",
    "selex": "IGNORE", # generic term
}

def normalize_target(name: str) -> str:
    """Normalize target string for matching."""
    if pd.isna(name):
        return ""
    
    s = str(name).lower()
    
    # Remove contents in parentheses if they are likely descriptions or abbreviations we don't need
    # formatting like "Target (Abbr)" -> we want to match Abbr too, so careful.
    # Strategy: Keep both full and parts.
    
    # Generic cleaning
    s = re.sub(r'stock solution', '', s)
    s = re.sub(r'\bhuman\b', '', s)
    s = re.sub(r'\brecombinant\b', '', s)
    s = re.sub(r'\bprotein\b', '', s)
    s = re.sub(r'\baptamer\b', '', s)
    s = re.sub(r'\bclone\b', '', s)
    s = re.sub(r'[,;-]', ' ', s) # Replace separators with space
    s = re.sub(r'\s+', ' ', s).strip()
    
    return s

def lookup_uniprot_api(query: str) -> str:
    """Query UniProt API."""
    # Rate limit check
    time.sleep(0.3)
    
    base = "https://rest.uniprot.org/uniprotkb/search"
    # Search for human by default, or general if not found
    queries = [
        f'(name:"{query}") AND (organism_id:9606)', # Human
        f'(name:"{query}")', # Any organism
        f'(gene:"{query}") AND (organism_id:9606)' # Gene name
    ]
    
    for q in queries:
        try:
            resp = requests.get(base, params={'query': q, 'format': 'json', 'size': 1, 'fields': 'accession'}, timeout=5)
            if resp.status_code == 200:
                data = resp.json()
                if data.get('results'):
                    return data['results'][0]['primaryAccession']
        except Exception as e:
            logger.warning(f"API Error for {query}: {e}")
            
    return None

def main():
    root = Path(__file__).parent.parent.parent
    in_file = root / "data" / "finetune" / "integrated_aptamer_dataset.csv"
    out_file = root / "data" / "finetune" / "finetune_ready_dataset.csv"
    
    logger.info("Starting Enhanced Mapping...")
    df = pd.read_csv(in_file)
    logger.info(f"Loaded {len(df)} entries. Missing UniProt: {df['uniprot_id'].isna().sum()}")
    
    # Cache for API calls to avoid repetition
    api_cache = {}
    
    mapped_count = 0
    
    for idx, row in df.iterrows():
        # Skip if already has UniProt
        if pd.notna(row['uniprot_id']) and row['uniprot_id'] != 'nan':
            continue
            
        raw_target = str(row['target_name'])
        clean = normalize_target(raw_target)
        
        # 1. Direct Dictionary Match (Cleaned)
        found_id = None
        for k, v in KNOWN_MAPPINGS.items():
            if k in clean: # Substring match (e.g. "thrombin" in "alpha-thrombin")
                found_id = v
                break
        
        # 2. Try raw parts (useful for "E. coli" etc)
        if not found_id:
            for k, v in KNOWN_MAPPINGS.items():
                if k in raw_target.lower():
                    found_id = v
                    break
        
        # 3. API Lookup (if enough distinct chars)
        if not found_id and len(clean) > 3:
            if clean in api_cache:
                found_id = api_cache[clean]
            else:
                # Limit API calls to avoid 1000s of requests if predictable
                # Just try top ones? No, user wants maximum yield.
                # Use a simplified query term
                query_term = clean.split()[0] if clean else ""
                if len(query_term) > 3:
                    found_id = lookup_uniprot_api(clean)
                    api_cache[clean] = found_id
        
        if found_id:
            df.at[idx, 'uniprot_id'] = found_id
            mapped_count += 1
            if mapped_count % 50 == 0:
                logger.info(f"Mapped {mapped_count} targets... Last: {raw_target} -> {found_id}")
                
    logger.info(f"Mapping Complete. New Mappings: {mapped_count}")
    logger.info(f"Final Missing UniProt: {df['uniprot_id'].isna().sum()}")
    
    # Save the FULL dataset (mapped)
    df.to_csv(root / "data" / "finetune" / "integrated_aptamer_dataset_mapped.csv", index=False)
    
    # Save the READY dataset (Kd + UniProt)
    ready = df[df['kd_nm'].notna() & df['uniprot_id'].notna()]
    ready.to_csv(out_file, index=False)
    logger.info(f"Saved ready dataset ({len(ready)} entries) to {out_file}")

if __name__ == "__main__":
    main()
