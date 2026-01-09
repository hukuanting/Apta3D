"""
Integrate aptamer datasets from multiple sources for fine-tuning (v2).

Data sources:
1. UTexas Aptamer Database (Zenodo) - 1,495 aptamers with Kd
2. Apta-Index v2 (aptagen_with_kd_v2.csv) - Scraped data with Kd and Sequences
3. Existing filtered_interaction.csv - 476 aptamer-protein pairs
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
    # Remove common prefixes like 5' 3'
    seq = re.sub(r"^5'|3'$", "", str(seq).strip())
    # Keep only ATCGU (RNA and DNA)
    seq = re.sub(r"[^ATCGU]", "", seq.upper())
    return seq


def parse_kd(kd_str, unit_str=None) -> float:
    """Parse Kd value to nM (nanomolar)."""
    if pd.isna(kd_str):
        return np.nan
    
    kd_str = str(kd_str).strip().lower()
    
    # Try to extract numeric value if not passed separately
    val_match = re.search(r'([\d.]+)', kd_str)
    if not val_match:
        return np.nan
        
    value = float(val_match.group(1))
    
    # Determined unit
    unit = 'nm'
    if unit_str and not pd.isna(unit_str):
        unit = str(unit_str).lower().strip()
    elif 'um' in kd_str or 'µm' in kd_str:
        unit = 'um'
    elif 'mm' in kd_str:
        unit = 'mm'
    elif 'pm' in kd_str:
        unit = 'pm'
    
    # Convert to nM
    if unit in ['um', 'µm', 'micromolar']:
        value *= 1000  # µM to nM
    elif unit in ['mm', 'millimolar']:
        value *= 1_000_000  # mM to nM
    elif unit in ['pm', 'picomolar']:
        value /= 1000  # pM to nM
    
    return value


def extract_target_from_name(name):
    """Extract target name from aptamer name string."""
    if pd.isna(name):
        return "Unknown"
    
    name = str(name).strip()
    
    # Common patterns: "Target Name Aptamer", "Aptamer against Target"
    # Or simply "Target Name"
    # But usually the scraper captured something like "Lup an 1 allergen..."
    # We'll just return the name as target for now, and let the mapper clean it up.
    # But if it ends with "(SGQ)" or similar, maybe clean it.
    
    # Remove "Aptamer" suffix/prefix
    clean = re.sub(r'aptamer', '', name, flags=re.IGNORECASE)
    clean = re.sub(r'\s+', ' ', clean).strip()
    
    return clean


def load_utexas(filepath: Path) -> pd.DataFrame:
    """Load and clean UTexas dataset."""
    logger.info(f"Loading UTexas dataset: {filepath}")
    df = pd.read_csv(filepath, encoding='latin-1')
    
    # Find relevant columns
    seq_col = [c for c in df.columns if 'sequence' in c.lower() and 'aptamer' in c.lower()][0]
    target_col = [c for c in df.columns if c.strip().lower() == 'target'][0]
    kd_col = [c for c in df.columns if 'kd' in c.lower() and 'nm' in c.lower()][0]
    na_type_col = [c for c in df.columns if 'nucleic acid' in c.lower()][0]
    
    result = pd.DataFrame({
        'source': 'utexas',
        'target': df[target_col].astype(str).str.strip(),
        'sequence': df[seq_col].apply(clean_sequence),
        'kd_nm': df[kd_col].apply(parse_kd),
        'nucleic_acid_type': df[na_type_col].astype(str).str.strip(),
        'uniprot_id': np.nan,
        'pdb_file': np.nan
    })
    
    # Filter for DNA aptamers only (for AptaGen-3D model)
    dna_mask = result['nucleic_acid_type'].str.lower().str.contains('dna', na=False)
    result = result[dna_mask].copy()
    
    logger.info(f"UTexas: {len(result)} DNA aptamers loaded")
    return result


def load_aptaindex_v2(filepath: Path) -> pd.DataFrame:
    """Load Apta-Index v2 scraped dataset."""
    logger.info(f"Loading Apta-Index v2 dataset: {filepath}")
    df = pd.read_csv(filepath)
    
    # Parse Kd
    kds = []
    for _, row in df.iterrows():
        kds.append(parse_kd(row.get('kd_value'), row.get('kd_unit')))
    
    # Parse Target from Name/Target
    targets = []
    for _, row in df.iterrows():
        # Ideally use target column if valid, else extracted from name
        # Since scraper v2 might have empty target col (CSV writer bug), rely on name
        name_target = extract_target_from_name(row.get('name'))
        targets.append(name_target)
        
    result = pd.DataFrame({
        'source': 'apta_index_v2',
        'target': targets,
        'sequence': df['sequence'].apply(clean_sequence),
        'kd_nm': kds,
        'nucleic_acid_type': df['chemistry'].fillna('DNA'),
        'uniprot_id': np.nan,
        'pdb_file': np.nan
    })
    
    logger.info(f"Apta-Index v2: {len(result)} aptamers loaded")
    return result


def load_existing(filepath: Path) -> pd.DataFrame:
    """Load existing filtered_interaction.csv."""
    logger.info(f"Loading existing dataset: {filepath}")
    df = pd.read_csv(filepath)
    
    result = pd.DataFrame({
        'source': 'existing',
        'target': df['TargetID'].astype(str).str.strip(),  # UniProt ID as target
        'sequence': df['Sequence'].apply(clean_sequence),
        'kd_nm': np.nan,
        'nucleic_acid_type': 'ssDNA',
        'uniprot_id': df['TargetID'].astype(str).str.strip(),
        'pdb_file': df['pdb_filename'].astype(str).str.strip() if 'pdb_filename' in df.columns else np.nan
    })
    
    logger.info(f"Existing: {len(result)} aptamers loaded")
    return result


def deduplicate(df: pd.DataFrame) -> pd.DataFrame:
    """Remove duplicate sequences, keeping the one with most information."""
    logger.info(f"Deduplicating {len(df)} entries...")
    
    # Sort to prioritize entries with Kd
    df['has_kd'] = df['kd_nm'].notna().astype(int)
    # df['has_uniprot'] = (df['uniprot_id'].notna() & (df['uniprot_id'] != 'nan')).astype(int)
    # Prefer Apta-Index v2 as it's freshest
    df['is_v2'] = (df['source'] == 'apta_index_v2').astype(int)
    
    df['priority'] = df['has_kd'] * 2 + df['is_v2']
    
    # Sort by priority (descending) then sequence length
    df = df.sort_values(['priority', 'sequence'], ascending=[False, True])
    
    # Keep first occurrence of each sequence
    df = df.drop_duplicates(subset=['sequence'], keep='first')
    
    # Clean up
    df = df.drop(columns=['has_kd', 'is_v2', 'priority'])
    
    logger.info(f"After deduplication: {len(df)} unique aptamers")
    return df


def main():
    # Setup paths
    project_root = Path(__file__).parent.parent.parent
    raw_dir = project_root / "data" / "finetune" / "raw"
    output_dir = project_root / "data" / "finetune"
    
    logger.info("=" * 60)
    logger.info("Aptamer Dataset Integration V2")
    logger.info("=" * 60)
    
    datasets = []
    
    # Load Apta-Index V2 (New Scrape)
    aptaindex_path = raw_dir / "aptagen_with_kd_v2.csv"
    if aptaindex_path.exists():
        try:
            datasets.append(load_aptaindex_v2(aptaindex_path))
        except Exception as e:
            logger.error(f"Failed to load Apta-Index v2: {e}")
            
    # Load UTexas
    utexas_path = raw_dir / "utexas_aptamers.csv"
    if utexas_path.exists():
        try:
            datasets.append(load_utexas(utexas_path))
        except Exception as e:
            logger.error(f"Failed to load UTexas: {e}")

    # Load existing
    existing_path = output_dir / "filtered_interaction.csv"
    if existing_path.exists():
        try:
            datasets.append(load_existing(existing_path))
        except Exception as e:
            logger.error(f"Failed to load existing: {e}")
    
    # Combine
    if not datasets:
        logger.error("No datasets found!")
        return
    
    combined = pd.concat(datasets, ignore_index=True)
    logger.info(f"Combined total: {len(combined)} entries")
    
    # Filter: minimum sequence length
    combined = combined[combined['sequence'].str.len() >= 10].copy()
    logger.info(f"After length filter (>=10 bp): {len(combined)}")
    
    # Deduplicate
    combined = deduplicate(combined)
    
    # Compute log10(Kd) for training
    combined['log_kd'] = np.log10(combined['kd_nm'].replace(0, np.nan))
    
    # Statistics
    logger.info("\n" + "=" * 60)
    logger.info("INTEGRATED DATASET STATISTICS")
    logger.info("=" * 60)
    logger.info(f"Total unique aptamers: {len(combined)}")
    logger.info(f"With Kd values: {combined['kd_nm'].notna().sum()}")
    
    logger.info(f"\nSource breakdown:")
    logger.info(combined['source'].value_counts().to_string())
    
    # Save
    output_file = output_dir / "integrated_aptamer_dataset.csv"
    combined.to_csv(output_file, index=False)
    logger.info(f"\nSaved to: {output_file}")


if __name__ == "__main__":
    main()
