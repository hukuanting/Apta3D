
import os
import sys
from Bio.PDB import MMCIFParser, PDBIO

def cif_to_pdb(cif_file, pdb_file):
    parser = MMCIFParser()
    structure = parser.get_structure("protein", cif_file)
    io = PDBIO()
    io.set_structure(structure)
    io.save(pdb_file)

def convert_directory(input_dir, output_dir):
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    for filename in os.listdir(input_dir):
        if filename.endswith(".cif"):
            cif_path = os.path.join(input_dir, filename)
            pdb_filename = os.path.splitext(filename)[0] + ".pdb"
            pdb_path = os.path.join(output_dir, pdb_filename)
            try:
                print(f"Converting {cif_path} to {pdb_path}...")
                cif_to_pdb(cif_path, pdb_path)
                print(f"Successfully converted {filename}")
            except Exception as e:
                print(f"Could not convert {filename}: {e}")

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: py cif_to_pdb.py <input_directory> <output_directory>")
        sys.exit(1)
    
    input_directory = sys.argv[1]
    output_directory = sys.argv[2]
    
    convert_directory(input_directory, output_directory)
