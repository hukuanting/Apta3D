import os
import csv
import argparse
import logging
from pathlib import Path
from multiprocessing import Pool
from tqdm import tqdm
from pdbfixer import PDBFixer
from openmm.app import PDBFile
from Bio.PDB import PDBParser, PDBIO, Select

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

class NonHetSelect(Select):
    def accept_residue(self, residue):
        return residue.id[0] == " "

def sanitize_pdb(input_path, temp_path):
    """
    Read PDB with Biopython, remove bad B-factors/Occupancies, save to temp.
    """
    try:
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure('temp', str(input_path))
        
        # Clean bad values
        for atom in structure.get_atoms():
            if atom.bfactor is None or isinstance(atom.bfactor, str):
                atom.set_bfactor(0.0)
            if atom.occupancy is None or isinstance(atom.occupancy, str):
                atom.set_occupancy(1.0)
                
        io = PDBIO()
        io.set_structure(structure)
        io.save(str(temp_path), NonHetSelect())
        return True
    except Exception as e:
        logger.warning(f"Sanitization failed for {input_path.name}: {e}")
        return False

def clean_pdb(input_path, output_path):
    if output_path.exists():
        return True
        
    # Temp file for sanitized input
    temp_path = output_path.parent / f"temp_{input_path.name}"
    
    if not sanitize_pdb(input_path, temp_path):
        # If sanitization fails, try using original (might fail in PDBFixer)
        temp_path = input_path
        
    try:
        fixer = PDBFixer(filename=str(temp_path))
        fixer.findMissingResidues()
        fixer.findNonstandardResidues()
        fixer.replaceNonstandardResidues()
        fixer.removeHeterogens(keepWater=False) # Explicitly remove heterogens
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(7.0)
        
        with open(output_path, 'w') as f:
            PDBFile.writeFile(fixer.topology, fixer.positions, f, keepIds=True)
            
        # Cleanup temp
        if temp_path != input_path and temp_path.exists():
            os.remove(temp_path)
            
        return True
    except Exception as e:
        logger.error(f"Error cleaning {input_path.name}: {e}")
        # Cleanup temp
        if temp_path != input_path and temp_path.exists():
            try: os.remove(temp_path)
            except: pass
        return False

def load_target_names(mapping_csv, protein_col):
    target_names = set()
    with open(mapping_csv, newline='', encoding='utf-8') as f:
        reader = csv.DictReader(f)
        if protein_col not in reader.fieldnames:
            raise ValueError(f"Column '{protein_col}' not found in {mapping_csv}")
        for row in reader:
            raw = (row.get(protein_col) or "").strip()
            if not raw:
                continue
            base = os.path.basename(raw)
            if not base:
                continue
            stem, _ = os.path.splitext(base)
            if base.lower() == "nan" or stem.lower() == "nan":
                continue
            target_names.add(base)
    return target_names

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input_dir', required=True)
    parser.add_argument('--output_dir', required=True)
    parser.add_argument('--mapping_csv', default=None)
    parser.add_argument('--protein_col', default='protein_pdb_path')
    parser.add_argument('--workers', type=int, default=8)
    args = parser.parse_args()

    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    files = list(input_dir.glob('*.pdb'))
    if args.mapping_csv:
        target_names = load_target_names(args.mapping_csv, args.protein_col)
        if not target_names:
            logger.warning("No target proteins found in mapping; nothing to do.")
            return
        available = {f.name.lower(): f for f in files}
        selected = []
        missing = []
        for name in sorted(target_names):
            f = available.get(name.lower())
            if f is None:
                missing.append(name)
            else:
                selected.append(f)
        if missing:
            logger.warning(f"Missing {len(missing)} proteins from input_dir. First 10: {missing[:10]}")
        files = selected
    tasks = [(f, output_dir / f.name) for f in files]

    with Pool(args.workers) as pool:
        results = list(tqdm(pool.starmap(clean_pdb, tasks), total=len(tasks), desc="Cleaning"))
    
    logger.info(f"Done. Success: {sum(results)}/{len(results)}")

if __name__ == "__main__":
    main()
