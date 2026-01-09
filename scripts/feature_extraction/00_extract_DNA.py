import os
import argparse
import logging
import csv
from pathlib import Path
from Bio.PDB import PDBParser, MMCIFParser
from Bio.SeqUtils import seq1
import warnings
from tqdm import tqdm

# Suppress Biopython warnings
warnings.filterwarnings("ignore")

# Setup logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)

def get_dna_sequence(chain):
    """Extract sequence from a DNA chain."""
    # Standard DNA residue names
    dna_residues = {'DA', 'DT', 'DC', 'DG', 'DI', 'A', 'T', 'C', 'G', 'U'}
    
    seq = []
    is_dna = False
    
    for residue in chain:
        # Remove whitespace and check if it's a standard nucleic acid
        resname = residue.get_resname().strip()
        
        # Simple heuristic: if it contains DNA residues, treat as DNA
        # PDB format often uses DA, DT, DC, DG
        # CIF might use A, T, C, G with specific entity types, but here we look at resnames
        if resname in dna_residues:
            # Map to 1-letter code
            # DA->A, DT->T, etc.
            if len(resname) == 2 and resname[0] == 'D':
                seq.append(resname[1])
            else:
                seq.append(resname)
            is_dna = True
    
    if is_dna and len(seq) > 0:
        return "".join(seq)
    return None

def process_file(file_path):
    """Process a single PDB/CIF file and extract DNA sequences."""
    try:
        parser = MMCIFParser(QUIET=True) if file_path.suffix == '.cif' else PDBParser(QUIET=True)
        structure = parser.get_structure(file_path.stem, file_path)
        
        results = []
        
        # Iterate over all models (usually just one)
        for model in structure:
            for chain in model:
                seq = get_dna_sequence(chain)
                if seq:
                    # Found a DNA chain
                    results.append({
                        'pdb_id': file_path.stem,
                        'chain_id': chain.id,
                        'sequence': seq,
                        'length': len(seq),
                        'file_path': str(file_path)
                    })
        return results
        
    except Exception as e:
        logger.error(f"Error processing {file_path.name}: {e}")
        return []

def main():
    parser = argparse.ArgumentParser(description='00_extract_DNA: Extract DNA sequences from raw files')
    parser.add_argument('--input_dir', required=True, help='Directory containing raw PDB/CIF files')
    parser.add_argument('--output_csv', required=True, help='Output CSV file path')
    
    args = parser.parse_args()
    
    input_path = Path(args.input_dir)
    output_csv = Path(args.output_csv)
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    
    # Collect files (both .pdb and .cif)
    files = list(input_path.glob('*.pdb')) + list(input_path.glob('*.cif'))
    logger.info(f"Found {len(files)} files in {input_path}")
    
    # Check if output already exists - skip if so
    if output_csv.exists():
        logger.info(f"Output CSV already exists: {output_csv}. Skipping extraction.")
        return
    
    all_dna_records = []
    
    for f in tqdm(files, desc="Extracting DNA"):
        records = process_file(f)
        all_dna_records.extend(records)
        
    # Write to CSV
    if all_dna_records:
        keys = all_dna_records[0].keys()
        with open(output_csv, 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=keys)
            writer.writeheader()
            writer.writerows(all_dna_records)
        logger.info(f"Successfully extracted {len(all_dna_records)} DNA sequences to {output_csv}")
    else:
        logger.warning("No DNA sequences found!")

if __name__ == '__main__':
    main()
