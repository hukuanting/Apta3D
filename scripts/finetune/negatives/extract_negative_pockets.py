import os
import sys
import argparse
import logging
import subprocess
import shutil
import random
import numpy as np
from pathlib import Path
from Bio.PDB import PDBParser, PDBIO, Select, NeighborSearch

# Setup logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

class ResidueSelect(Select):
    """Selects entire residues from a set of residue objects."""
    def __init__(self, residues):
        self.residue_set = set(residues)
    def accept_residue(self, residue):
        return residue in self.residue_set

def run_fpocket(pdb_path):
    """Run fpocket via Docker and return the output directory."""
    pdb_path = Path(pdb_path).resolve()
    pdb_dir = pdb_path.parent
    pdb_name = pdb_path.name
    
    try:
        # Check if docker is in PATH
        if not shutil.which("docker"):
            logger.warning("Docker not found in PATH. Skipping Docker fpocket.")
            return None
            
        # Command to run fpocket via Docker
        cmd = [
            "docker", "run", "--rm",
            "-v", f"{pdb_dir}:/data",
            "fpocket/fpocket",
            "fpocket", "-f", f"/data/{pdb_name}"
        ]
        
        logger.info(f"Running fpocket via Docker for {pdb_name}...")
        subprocess.run(cmd, check=True, capture_output=True)
        
        # fpocket creates a directory named {stem}_out in the same folder
        out_dir = pdb_dir / f"{pdb_path.stem}_out"
        return out_dir
    except Exception as e:
        logger.warning(f"Docker fpocket failed for {pdb_path.name}: {e}")
        return None

def get_pocket_centers(fpocket_out_dir):
    """Parse pocket pdb files and calculate their geometric centers."""
    centers = []
    pockets_path = fpocket_out_dir / "pockets"
    if not pockets_path.exists():
        return centers
    
    parser = PDBParser(QUIET=True)
    for p_file in sorted(pockets_path.glob("pocket*_atm.pdb")): # Use atm.pdb for better center
        try:
            struct = parser.get_structure('p', str(p_file))
            coords = np.array([a.get_coord() for a in struct.get_atoms()])
            if len(coords) > 0:
                centers.append(coords.mean(axis=0))
        except: pass
    return centers

def detect_pockets_python(structure, num_pockets=5, radius=10.0):
    """
    A lightweight geometric pocket detector.
    Identifies surface regions with high 'concavity' by looking for clusters 
    where the local geometric center is significantly shifted from the atom itself.
    """
    atoms = list(structure.get_atoms())
    coords = np.array([a.get_coord() for a in atoms])
    ns = NeighborSearch(atoms)
    
    concavity_scores = []
    
    # Sample atoms to speed up calculation if structure is huge
    sample_size = min(len(atoms), 2000)
    sample_indices = np.random.choice(len(atoms), sample_size, replace=False)
    
    for idx in sample_indices:
        atom = atoms[idx]
        # Find neighbors in local sphere
        neighbors = ns.search(atom.get_coord(), radius, level='A')
        if len(neighbors) < 10:
            concavity_scores.append(0)
            continue
            
        # Local geometric center of neighbors
        local_coords = np.array([n.get_coord() for n in neighbors])
        local_center = local_coords.mean(axis=0)
        
        # Distance between atom and local center of its neighbors
        # High distance usually means the atom is on a 'ledge' or in a 'hole'
        score = np.linalg.norm(atom.get_coord() - local_center)
        concavity_scores.append(score)
        
    # Pick top N atoms with highest concavity scores as pocket centers
    top_indices = np.argsort(concavity_scores)[-num_pockets:]
    centers = [atoms[sample_indices[i]].get_coord() for i in top_indices]
    
    return centers

def extract_residues_around_points(structure, centers, base_name, output_dir, prefix="pocket", radius=15.0):
    """Extract full residues within radius of given center points."""
    atoms = list(structure.get_atoms())
    if not atoms:
        logger.warning(f"No atoms found in structure for {base_name}!")
        return []
        
    ns = NeighborSearch(atoms)
    io = PDBIO()
    io.set_structure(structure)
    
    generated_files = []
    for i, center in enumerate(centers):
        neighbors = ns.search(center, radius, level='A')
        
        # Collect full residues
        patch_residues = set()
        for atom in neighbors:
            patch_residues.add(atom.get_parent())
            
        # Size filter (ensure it's not too small or too huge)
        if 20 < len(patch_residues) < 400:
            file_name = f"{base_name}_{prefix}{i}_interface.pdb"
            save_path = output_dir / file_name
            io.save(str(save_path), ResidueSelect(patch_residues))
            generated_files.append(save_path)
            
    return generated_files

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input_dir', required=True, help="Minimized PDBs")
    parser.add_argument('--output_dir', required=True)
    parser.add_argument('--radius', type=float, default=15.0)
    args = parser.parse_args()
    
    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    pdb_files = list(input_dir.glob("*_minimized.pdb"))
    logger.info(f"Processing {len(pdb_files)} negative proteins...")
    
    parser = PDBParser(QUIET=True)
    
    for pdb_f in pdb_files:
        base_name = pdb_f.stem.replace("_minimized", "")
        
        # SKIP if any interface/patch file already exists for this protein
        existing = list(output_dir.glob(f"{base_name}_*interface.pdb"))
        if existing:
            logger.info(f"Skipping {pdb_f.name}, {len(existing)} patches already exist.")
            continue
            
        try:
            structure = parser.get_structure('orig', str(pdb_f))
        except: continue
        
        # 1. Try Docker fpocket
        fp_out = run_fpocket(pdb_f)
        pocket_centers = get_pocket_centers(fp_out) if fp_out else []
        
        if pocket_centers:
            # Success with Docker
            patches = extract_residues_around_points(structure, pocket_centers, base_name, output_dir, prefix="pocket", radius=args.radius)
            logger.info(f"✅ Success! Generated {len(patches)} patches using Docker fpocket for {pdb_f.name}")
        else:
            # 2. Fallback: Python Detector
            logger.info(f"🔄 Docker fpocket failed or skipped. Trying internal geometric detector for {pdb_f.name}...")
            pocket_centers = detect_pockets_python(structure, num_pockets=5)
            
            if pocket_centers:
                patches = extract_residues_around_points(structure, pocket_centers, base_name, output_dir, prefix="geom", radius=args.radius)
                logger.info(f"✅ Generated {len(patches)} patches using geometric detector for {pdb_f.name}")
            else:
                # 3. Last Resort: Random Patches
                logger.warning(f"⚠️ Detection failed for {pdb_f.name}. Using random surface patches.")
                atoms = list(structure.get_atoms())
                random_centers = [random.choice(atoms).get_coord() for _ in range(5)]
                patches = extract_residues_around_points(structure, random_centers, base_name, output_dir, prefix="patch", radius=args.radius)
                logger.info(f"Generated {len(patches)} random patches for {pdb_f.name}")
        
        # Cleanup
        if fp_out and fp_out.exists():
            try: shutil.rmtree(fp_out)
            except: pass

if __name__ == "__main__":
    main()
