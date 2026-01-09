import sys
import os
import subprocess
import numpy as np
from Bio.PDB import PDBParser, PDBIO, MMCIFParser, MMCIFIO
from Bio.PDB.SASA import ShrakeRupley

# Add the utils directory to the path - use absolute path to ensure it works from any working directory
try:
    script_dir = os.path.dirname(os.path.abspath(__file__))
except NameError:
    # Fallback when __file__ is not defined (e.g., when called via exec)
    import inspect
    script_dir = os.path.dirname(os.path.abspath(inspect.getfile(inspect.currentframe())))

utils_dir = os.path.join(os.path.dirname(script_dir), 'utils')
if utils_dir not in sys.path:
    sys.path.insert(0, utils_dir)

try:
    from pdb_io_fix import FixedPDBIO
except ImportError:
    # Fallback: try to find utils directory relative to current working directory
    import glob
    possible_utils = glob.glob("**/utils/pdb_io_fix.py", recursive=True)
    if possible_utils:
        utils_dir = os.path.dirname(possible_utils[0])
        sys.path.insert(0, utils_dir)
        from pdb_io_fix import FixedPDBIO
    else:
        print("Warning: Could not import FixedPDBIO, falling back to standard PDBIO")
        FixedPDBIO = PDBIO

def calculate_sasa_biopython(input_pdb, output_pdb):
    """
    Calculate SASA using BioPython's ShrakeRupley algorithm as fallback.
    Supports both PDB and CIF formats.
    """
    try:
        print(f"Using BioPython SASA calculation for {input_pdb}...")
        
        is_cif = str(input_pdb).endswith('.cif')
        
        # Parse the input structure
        if is_cif:
            parser = MMCIFParser(QUIET=True)
            structure = parser.get_structure('complex', str(input_pdb))
        else:
            parser = PDBParser(QUIET=True)
            structure = parser.get_structure('complex', str(input_pdb))
        
        # Calculate SASA using Shrake-Rupley algorithm
        sr = ShrakeRupley()
        sr.compute(structure, level="A")  # Compute at atom level
        
        # Update B-factors with SASA values
        for atom in structure.get_atoms():
            sasa_value = atom.sasa if hasattr(atom, 'sasa') else 0.0
            atom.set_bfactor(sasa_value)
        
        # Ensure output directory exists
        os.makedirs(os.path.dirname(str(output_pdb)), exist_ok=True)
        
        # Save the structure with SASA values
        if is_cif or str(output_pdb).endswith('.cif'):
            io = MMCIFIO()
            io.set_structure(structure)
            io.save(str(output_pdb))
        else:
            io = FixedPDBIO()
            io.set_structure(structure)
            io.save(str(output_pdb))
        
        print(f"BioPython SASA calculation complete. Output saved to {output_pdb}")
        
        # Calculate some statistics
        sasa_values = [atom.get_bfactor() for atom in structure.get_atoms()]
        if sasa_values:
            print(f"SASA statistics: min={min(sasa_values):.2f}, max={max(sasa_values):.2f}, mean={np.mean(sasa_values):.2f}")
        
    except Exception as e:
        sys.stderr.write(f"BioPython SASA calculation failed: {e}\n")
        sys.exit(1)

def run_freesasa(input_pdb, output_pdb):
    """
    Uses the freesasa command-line tool to calculate SASA and
    generate a new PDB file with SASA values in the B-factor column.
    """
    try:
        print(f"Starting SASA calculation for {input_pdb} using FreeSASA...")
        
        # Command: freesasa --pdb-output=<output_file> <input_file>
        # This command directly creates the desired output PDB with SASA in B-factors.
        
        # Check if input is CIF. FreeSASA supports CIF input, but its output format control is limited.
        # If we want CIF output, we might need to use BioPython.
        if str(input_pdb).endswith('.cif') or str(output_pdb).endswith('.cif'):
             print(f"Input/Output is CIF, using BioPython for SASA to ensure correct format handling.")
             calculate_sasa_biopython(input_pdb, output_pdb)
             return

        command = ["freesasa", f"--pdb-output={output_pdb}", input_pdb]
        
        # Using a 10-minute timeout, which should be more than enough for freesasa.
        process = subprocess.run(
            command,
            capture_output=True,
            text=True,
            check=True, # This will raise a CalledProcessError if freesasa returns a non-zero exit code.
            timeout=None
        )
        
        print(f"FreeSASA calculation complete. Output saved to {output_pdb}")
        if process.stdout:
            # FreeSASA outputs results to stdout, which can be useful for logging.
            print("FreeSASA stdout:\n", process.stdout)
        if process.stderr:
            # Log any messages from stderr, just in case.
            print("FreeSASA stderr:\n", process.stderr)

    except FileNotFoundError:
        print("FreeSASA command not found. Falling back to BioPython SASA calculation...")
        calculate_sasa_biopython(input_pdb, output_pdb)
    except subprocess.CalledProcessError as e:
        print(f"FreeSASA failed with error: {e.stderr}. Falling back to BioPython...")
        calculate_sasa_biopython(input_pdb, output_pdb)
    except subprocess.TimeoutExpired:
        print(f"FreeSASA timed out for {input_pdb}. Falling back to BioPython...")
        calculate_sasa_biopython(input_pdb, output_pdb)
    except Exception as e:
        print(f"FreeSASA unexpected error: {e}. Falling back to BioPython...")
        calculate_sasa_biopython(input_pdb, output_pdb)

def process_directory(input_dir, output_dir):
    """Batch process directory"""
    input_path = os.path.abspath(input_dir)
    output_path = os.path.abspath(output_dir)
    os.makedirs(output_path, exist_ok=True)
    
    # Find PDB and CIF files
    files = [f for f in os.listdir(input_path) if f.endswith('.pdb') or f.endswith('.cif')]
    
    if not files:
        print(f"Warning: No PDB/CIF files found in {input_path}")
        return

    success_count = 0
    print(f"Found {len(files)} files in {input_path}")
    
    for filename in files:
        input_file = os.path.join(input_path, filename)
        
        # Determine output filename (keep extension or standardize?)
        # FreeSASA output format depends on input/flags. 
        # Here we try to keep the same extension or default to .pdb if using BioPython fallback
        base_name = os.path.splitext(filename)[0]
        ext = os.path.splitext(filename)[1]
        
        # We append _sasa to distinguish
        output_filename = f"{base_name}_sasa{ext}"
        output_file = os.path.join(output_path, output_filename)
        
        try:
            run_freesasa(input_file, output_file)
            success_count += 1
        except Exception as e:
            print(f"Failed to process {filename}: {e}")
            
    print(f"Completed: Successfully processed {success_count}/{len(files)} files")

if __name__ == "__main__":
    import argparse
    
    parser = argparse.ArgumentParser(description='Calculate SASA and save to B-factor column')
    parser.add_argument('input', help='Input PDB/CIF file or directory')
    parser.add_argument('output', help='Output PDB/CIF file or directory')
    parser.add_argument('--dir', action='store_true', help='Process directory instead of single file')
    
    args = parser.parse_args()
    
    if args.dir:
        process_directory(args.input, args.output)
    else:
        # Single file mode
        # Ensure output dir exists if it's a path
        output_dir = os.path.dirname(args.output)
        if output_dir:
            os.makedirs(output_dir, exist_ok=True)
        run_freesasa(args.input, args.output)
