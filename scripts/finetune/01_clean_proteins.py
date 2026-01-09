
import os
import argparse
import logging
from pathlib import Path
from multiprocessing import Pool
from tqdm import tqdm
from Bio.PDB import PDBParser, PDBIO, Select
from pdbfixer import PDBFixer
from openmm.app import PDBFile

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

class ProteinSelect(Select):
    def accept_residue(self, residue):
        return residue.id[0] == " "  # Standard residues only

def clean_pdb(input_path, output_path):
    try:
        fixer = PDBFixer(filename=str(input_path))
        fixer.findMissingResidues()
        fixer.findNonstandardResidues()
        fixer.replaceNonstandardResidues()
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(7.0)
        
        with open(output_path, 'w') as f:
            PDBFile.writeFile(fixer.topology, fixer.positions, f, keepIds=True)
        return True
    except Exception as e:
        logger.error(f"Error cleaning {input_path.name}: {e}")
        return False

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input_dir', required=True)
    parser.add_argument('--output_dir', required=True)
    parser.add_argument('--workers', type=int, default=8)
    args = parser.parse_args()

    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    files = list(input_dir.glob('*.pdb'))
    tasks = [(f, output_dir / f.name) for f in files]

    with Pool(args.workers) as pool:
        results = list(tqdm(pool.starmap(clean_pdb, tasks), total=len(tasks), desc="Cleaning"))
    
    logger.info(f"Done. Success: {sum(results)}/{len(results)}")

if __name__ == "__main__":
    main()
