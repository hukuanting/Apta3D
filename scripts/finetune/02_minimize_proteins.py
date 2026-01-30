import os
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

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input_dir', required=True)
    parser.add_argument('--output_dir', required=True)
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()

    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    files = list(input_dir.glob('*.pdb'))
    tasks = [(f, output_dir / f"{f.stem}_minimized.pdb") for f in files]

    with Pool(args.workers) as pool:
        results = list(tqdm(pool.starmap(minimize_pdb, tasks), total=len(tasks), desc="Minimizing"))
    
    logger.info(f"Done. Success: {sum(results)}/{len(results)}")

if __name__ == "__main__":
    main()