"""
Integrate aptamer datasets from multiple sources for fine-tuning.

Data sources:
1. UTexas Aptamer Database (Zenodo) - 1,495 aptamers with Kd
2. Apta-Index (aptagen_with_uniprot_and_pdb.csv) - 268 aptamers with UniProt/PDB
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


def parse_kd(kd_str) -> float:
    """Parse Kd value to nM (nanomolar)."""
    if pd.isna(kd_str):
        return np.nan
    
    kd_str = str(kd_str).strip().lower()
    
    # Try to extract numeric value
    match = re.search(r'([\d.]+)\s*[±+/-]*\s*[\d.]*\s*(nm|um|µm|mm|pm)?', kd_str)
    if not match:
        return np.nan
    
    value = float(match.group(1))
    unit = match.group(2) or 'nm'  # Default to nM
    
    # Convert to nM
    if unit in ['um', 'µm']:
        value *= 1000  # µM to nM
    elif unit == 'mm':
        value *= 1_000_000  # mM to nM
    elif unit == 'pm':
        value /= 1000  # pM to nM
    
    return value


def load_utexas(filepath: Path) -> pd.DataFrame:
    """Load and clean UTexas dataset."""
    logger.info(f"Loading UTexas dataset: {filepath}")
    df = pd.read_csv(filepath)
    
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


def load_aptaindex(filepath: Path) -> pd.DataFrame:
    """Load Apta-Index dataset."""
    logger.info(f"Loading Apta-Index dataset: {filepath}")
    df = pd.read_csv(filepath)
    
    result = pd.DataFrame({
        'source': 'apta_index',
        'target': df['Target'].astype(str).str.strip(),
        'sequence': df['Sequence'].apply(clean_sequence),
        'kd_nm': np.nan,  # Apta-Index doesn't have Kd in this file
        'nucleic_acid_type': 'ssDNA',  # scraper filtered for DNA
        'uniprot_id': df['UniProt_ID'].astype(str).str.strip(),
        'pdb_file': df['PDB_File'].astype(str).str.strip()
    })
    
    logger.info(f"Apta-Index: {len(result)} aptamers loaded")
    return result


def load_aptamer_raw(filepath: Path) -> pd.DataFrame:
    """
    Load original Apta-Index table (aptamer.csv).

    - 以 Sequence 為主，清理成純 ATCGU
    - 僅保留 DNA aptamer
    - Target 先暫存為 Applications 或 Aptamer description，之後交給 map_targets_to_uniprot 再清洗
    - 無 Kd / UniProt / PDB，之後由其它來源補齊
    """
    logger.info(f"Loading raw Apta-Index table: {filepath}")
    df = pd.read_csv(filepath)

    # 僅保留 DNA aptamer
    if "Aptamer Chemistry" in df.columns:
        chem = df["Aptamer Chemistry"].astype(str).str.upper()
        df = df[chem.str.contains("DNA", na=False)].copy()
    else:
        logger.warning("Column 'Aptamer Chemistry' not found in aptamer.csv, keeping all rows as fallback.")

    # 優先使用 Applications 當 target，其次用 Aptamer description
    target_series = None
    if "Applications" in df.columns:
        target_series = df["Applications"].astype(str)
    if "Aptamer description" in df.columns:
        desc = df["Aptamer description"].astype(str)
        target_series = desc if target_series is None else target_series.fillna(desc)

    if target_series is None:
        # 如果兩個欄位都不存在，就給個預設
        target_series = pd.Series(["Unknown"] * len(df))

    result = pd.DataFrame({
        "source": "aptamer_raw",
        "target": target_series.str.strip(),
        "sequence": df["Sequence"].apply(clean_sequence),
        "kd_nm": np.nan,
        "nucleic_acid_type": "ssDNA",
        "uniprot_id": np.nan,
        "pdb_file": np.nan,
    })

    logger.info(f"Aptamer raw: {len(result)} DNA aptamers loaded")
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
    
    # Sort to prioritize entries with Kd and UniProt
    df['has_kd'] = df['kd_nm'].notna().astype(int)
    df['has_uniprot'] = (df['uniprot_id'].notna() & (df['uniprot_id'] != 'nan')).astype(int)
    df['priority'] = df['has_kd'] + df['has_uniprot']
    
    # Sort by priority (descending) then sequence length
    df = df.sort_values(['priority', 'sequence'], ascending=[False, True])
    
    # Keep first occurrence of each sequence
    df = df.drop_duplicates(subset=['sequence'], keep='first')
    
    # Clean up
    df = df.drop(columns=['has_kd', 'has_uniprot', 'priority'])
    
    logger.info(f"After deduplication: {len(df)} unique aptamers")
    return df


def main():
    # Setup paths
    project_root = Path(__file__).parent.parent.parent
    raw_dir = project_root / "data" / "finetune" / "raw"
    output_dir = project_root / "data" / "finetune"
    
    logger.info("=" * 60)
    logger.info("Aptamer Dataset Integration")
    logger.info("=" * 60)
    
    datasets = []
    
    # Load raw aptamer table (Apta-Index 原始表，主要補充 sequence 與 target 描述)
    aptamer_raw_path = raw_dir / "aptamer.csv"
    if aptamer_raw_path.exists():
        try:
            datasets.append(load_aptamer_raw(aptamer_raw_path))
        except Exception as e:
            logger.error(f"Failed to load aptamer.csv: {e}")
    
    # Load UTexas
    utexas_path = raw_dir / "utexas_aptamers.csv"
    if utexas_path.exists():
        try:
            datasets.append(load_utexas(utexas_path))
        except Exception as e:
            logger.error(f"Failed to load UTexas: {e}")
    
    # Load Apta-Index
    aptaindex_path = raw_dir / "aptagen_with_uniprot_and_pdb.csv"
    if aptaindex_path.exists():
        try:
            datasets.append(load_aptaindex(aptaindex_path))
        except Exception as e:
            logger.error(f"Failed to load Apta-Index: {e}")
    
    # Load existing
    existing_path = output_dir / "filtered_interaction.csv"
    if existing_path.exists():
        try:
            datasets.append(load_existing(existing_path))
        except Exception as e:
            logger.error(f"Failed to load existing filtered_interaction.csv: {e}")
    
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
    logger.info(f"With UniProt IDs: {(combined['uniprot_id'].notna() & (combined['uniprot_id'] != 'nan')).sum()}")
    logger.info(f"With PDB files: {(combined['pdb_file'].notna() & (combined['pdb_file'] != 'nan')).sum()}")
    logger.info(f"\nSequence length stats:")
    logger.info(f"  Min: {combined['sequence'].str.len().min()}")
    logger.info(f"  Max: {combined['sequence'].str.len().max()}")
    logger.info(f"  Mean: {combined['sequence'].str.len().mean():.1f}")
    
    if combined['kd_nm'].notna().sum() > 0:
        logger.info(f"\nKd (nM) stats:")
        logger.info(f"  Min: {combined['kd_nm'].min():.2f}")
        logger.info(f"  Max: {combined['kd_nm'].max():.2f}")
        logger.info(f"  Median: {combined['kd_nm'].median():.2f}")
    
    logger.info(f"\nSource breakdown:")
    logger.info(combined['source'].value_counts().to_string())
    
    # Save
    output_file = output_dir / "integrated_aptamer_dataset.csv"
    combined.to_csv(output_file, index=False)
    logger.info(f"\nSaved to: {output_file}")


if __name__ == "__main__":
    main()
