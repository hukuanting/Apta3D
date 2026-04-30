import os
import csv
import argparse
import logging
from pathlib import Path
from multiprocessing import Pool
from tqdm import tqdm
from openmm.app import PDBFile, ForceField, Simulation, HBonds, NoCutoff
from openmm import LangevinMiddleIntegrator, unit, Platform

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

def minimize_pdb(input_path, output_path):
    if output_path.exists():
        return True
        
    try:
        pdb = PDBFile(str(input_path))
        forcefield = ForceField('amber14-all.xml', 'amber14/tip3pfb.xml')
        # Fix: use NoCutoff imported from openmm.app
        system = forcefield.createSystem(pdb.topology, nonbondedMethod=NoCutoff, constraints=HBonds)
        integrator = LangevinMiddleIntegrator(300*unit.kelvin, 1/unit.picosecond, 0.004*unit.picoseconds)
        
        try:
            platform = Platform.getPlatformByName('CUDA')
        except:
            platform = Platform.getPlatformByName('CPU')
            
        simulation = Simulation(pdb.topology, system, integrator, platform)
        simulation.context.setPositions(pdb.positions)
        simulation.minimizeEnergy()
        
        with open(output_path, 'w') as f:
            PDBFile.writeFile(simulation.topology, simulation.context.getState(getPositions=True).getPositions(), f, keepIds=True)
        return True
    except Exception as e:
        logger.error(f"Error minimizing {input_path.name}: {e}")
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
    parser.add_argument('--workers', type=int, default=4)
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
    tasks = [(f, output_dir / f"{f.stem}_minimized.pdb") for f in files]

    with Pool(args.workers) as pool:
        results = list(tqdm(pool.starmap(minimize_pdb, tasks), total=len(tasks), desc="Minimizing"))
    
    logger.info(f"Done. Success: {sum(results)}/{len(results)}")

if __name__ == "__main__":
    main()
