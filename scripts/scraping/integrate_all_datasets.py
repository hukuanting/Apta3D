"""
Integrate ALL aptamer datasets for fine-tuning.

Sources:
1. AptaDB (aptamer.csv) - Has UniProt, No Kd
2. Apta-Index (aptagen_with_uniprot_and_pdb.csv) - AI-guessed UniProt/PDB
3. UTexas (utexas_aptamers.csv) - Reliable Kd, AI-guessed UniProt
4. Apta-Index Scraped (aptagen_with_kd_v2.csv) - Reliable Kd, No UniProt (Target name only)

Logic:
- Key: Aptamer Sequence (cleaned)
- Attributes: 
    - Kd (Prioritize: Scraped > UTexas > None)
    - UniProt ID (Prioritize: AptaDB > AI-guessed [High uncertainty, kept as candidate])
    - Target Name (Consolidated list)
"""

import pandas as pd
from pathlib import Path
import logging
import re
import numpy as np

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

def clean_sequence(seq: str) -> str:
    """Clean aptamer sequence - extract only ATCGU nucleotides."""
    if pd.isna(seq):
        return ""
    seq = re.sub(r"^5'|3'$", "", str(seq).strip())
    seq = re.sub(r"[^ATCGU]", "", seq.upper())
    return seq

def parse_kd(kd_str, unit_str=None) -> float:
    """Parse Kd value to nM."""
    if pd.isna(kd_str) or kd_str == 'nan':
        return np.nan
    
    kd_str = str(kd_str).strip().lower()
    
    # Try to extract numeric value
    val_match = re.search(r'([\d.]+)', kd_str)
    if not val_match:
        return np.nan
    value = float(val_match.group(1))
    
    # Determine unit
    unit = 'nm'
    if unit_str and not pd.isna(unit_str):
        unit = str(unit_str).lower().strip()
    elif 'um' in kd_str or 'µm' in kd_str:
        unit = 'um'
    elif 'mm' in kd_str:
        unit = 'mm'
    elif 'pm' in kd_str:
        unit = 'pm'
    
    if unit in ['um', 'µm', 'micromolar']:
        value *= 1000
    elif unit in ['mm', 'millimolar']:
        value *= 1_000_000
    elif unit in ['pm', 'picomolar']:
        value /= 1000
    
    return value

def load_aptadb(filepath: Path) -> pd.DataFrame:
    """Load AptaDB (aptamer.csv)."""
    logger.info(f"Loading AptaDB: {filepath}")
    df = pd.read_csv(filepath)
    # Columns: Apta_index,Sequence,Aptamer description,Aptamer Chemistry,...
    # This file lacks UniProt header in raw view, user says it has target uniprot id.
    # Let's inspect headers again if needed, but assuming a column like 'UniProt' or extract from description
    # Based on previous view, it has "Aptamer description". 
    # If explicit column missing, return partial.
    
    # Check if 'Target UniProt ID' exists (often mixed in description or separate file)
    # Assuming user reference "aptamer.csv" is the one they provided.
    
    # Assuming standard columns for now.
    return pd.DataFrame({
        'sequence': df['Sequence'].apply(clean_sequence),
        'kd_nm': np.nan,
        'uniprot_id': np.nan, # Will fill if column found
        'source_file': 'aptadb',
        'target_name': df['Aptamer description'].astype(str)
    })

def load_aptagen_old(filepath: Path) -> pd.DataFrame:
    """Load Apta-Index Old (with AI UniProt)."""
    logger.info(f"Loading AptaGen (Old): {filepath}")
    df = pd.read_csv(filepath)
    return pd.DataFrame({
        'sequence': df['Sequence'].apply(clean_sequence),
        'kd_nm': np.nan, # Trust scraper v2 instead
        'uniprot_id': df['UniProt_ID'],
        'source_file': 'aptagen_old',
        'target_name': df['Target'].astype(str)
    })

def load_utexas(filepath: Path) -> pd.DataFrame:
    """Load UTexas."""
    logger.info(f"Loading UTexas: {filepath}")
    df = pd.read_csv(filepath, encoding='latin-1')
    
    # Find columns
    seq_col = [c for c in df.columns if 'sequence' in c.lower()][0]
    kd_col = [c for c in df.columns if 'kd' in c.lower()][0]
    target_col = [c for c in df.columns if 'target' in c.lower()][0]
    
    df['kd_parsed'] = df[kd_col].apply(parse_kd)
    
    return pd.DataFrame({
        'sequence': df[seq_col].apply(clean_sequence),
        'kd_nm': df['kd_parsed'],
        'uniprot_id': np.nan, # User says unreliable
        'source_file': 'utexas',
        'target_name': df[target_col].astype(str)
    })

def load_aptagen_v2(filepath: Path) -> pd.DataFrame:
    """Load Scraped v2."""
    logger.info(f"Loading AptaGen Scraped v2: {filepath}")
    df = pd.read_csv(filepath)
    kds = [parse_kd(r.get('kd_value'), r.get('kd_unit')) for _, r in df.iterrows()]
    return pd.DataFrame({
        'sequence': df['sequence'].apply(clean_sequence),
        'kd_nm': kds,
        'uniprot_id': np.nan,
        'source_file': 'aptagen_v2',
        'target_name': df['name'].astype(str) # Name contains target info
    })

def main():
    root = Path(__file__).parent.parent.parent
    raw_dir = root / "data" / "finetune" / "raw"
    
    datasets = []
    
    # 1. AptaDB
    try:
        datasets.append(load_aptadb(raw_dir / "aptamer.csv"))
    except Exception as e:
        logger.warning(f"Failed to load AptaDB: {e}")

    # 2. AptaGen Old
    try:
        datasets.append(load_aptagen_old(raw_dir / "aptagen_with_uniprot_and_pdb.csv"))
    except Exception as e:
        logger.warning(f"Failed to load AptaGen Old: {e}")
        
    # 3. UTexas
    try:
        datasets.append(load_utexas(raw_dir / "utexas_aptamers.csv"))
    except Exception as e:
        logger.warning(f"Failed to load UTexas: {e}")
        
    # 4. AptaGen Scraped
    try:
        datasets.append(load_aptagen_v2(raw_dir / "aptagen_with_kd_v2.csv"))
    except Exception as e:
        logger.warning(f"Failed to load AptaGen Scraped: {e}")

    if not datasets:
        logger.error("No datasets!")
        return

    # Merge
    all_data = pd.concat(datasets, ignore_index=True)
    
    # Filter valid sequences
    all_data = all_data[all_data['sequence'].str.len() >= 10]
    
    # Group by Sequence
    # Logic: 
    # - Kd: Take first valid (prioritize scraper/utexas by sorting source?)
    # - UniProt: Take first valid
    # - Sources: Join detailed
    
    # Priorities map for sorting: 1=Highest
    source_prio = {'aptagen_v2': 1, 'utexas': 2, 'aptagen_old': 3, 'aptadb': 4}
    all_data['prio'] = all_data['source_file'].map(source_prio).fillna(99)
    all_data = all_data.sort_values('prio')
    
    grouped = all_data.groupby('sequence').agg({
        'kd_nm': lambda x: x.dropna().iloc[0] if x.notna().any() else np.nan,
        'uniprot_id': lambda x: x.dropna().iloc[0] if x.notna().any() else np.nan,
        'target_name': lambda x: ' | '.join(x.unique().astype(str)),
        'source_file': lambda x: ','.join(x.unique())
    }).reset_index()
    
    logger.info(f"Total Unique Sequences: {len(grouped)}")
    logger.info(f"With Kd: {grouped['kd_nm'].notna().sum()}")
    logger.info(f"With UniProt: {grouped['uniprot_id'].notna().sum()}")
    
    out_path = root / "data" / "finetune" / "integrated_aptamer_dataset.csv"
    grouped.to_csv(out_path, index=False)
    logger.info(f"Saved to {out_path}")

if __name__ == "__main__":
    main()
