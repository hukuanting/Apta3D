
import os
import sys
from Bio.PDB import PDBParser, MMCIFParser, Polypeptide
from Bio.Data.IUPACData import protein_letters_3to1
import time

def extract_protein_sequences(pdb_dir, output_fasta):
    """
    Extracts protein sequences from all PDB and CIF files in a directory and saves them
    to a single FASTA file.

    Args:
        pdb_dir (str): The absolute path to the directory containing PDB/CIF files.
        output_fasta (str): The absolute path to the output FASTA file.
    """
    # Ensure the output directory exists
    output_dir = os.path.dirname(output_fasta)
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    pdb_parser = PDBParser(QUIET=True)
    cif_parser = MMCIFParser(QUIET=True)
    
    print(f"Starting sequence extraction from: {pdb_dir}")

    with open(output_fasta, 'w') as f_out:
        # Support both .pdb and .cif files
        structure_files = sorted([f for f in os.listdir(pdb_dir) 
                                 if f.lower().endswith(('.pdb', '.cif'))])
        total_files = len(structure_files)
        print(f"Found {total_files} structure files to process.")

        processed_chains = 0
        for i, filename in enumerate(structure_files):
            pdb_id = os.path.splitext(filename)[0]
            filepath = os.path.join(pdb_dir, filename)
            
            # Simple progress indicator
            sys.stdout.write(f"\rProcessing file {i+1}/{total_files}: {filename}...")
            sys.stdout.flush()

            try:
                # Choose parser based on file extension
                if filename.lower().endswith('.cif'):
                    structure = cif_parser.get_structure(pdb_id, filepath)
                else:
                    structure = pdb_parser.get_structure(pdb_id, filepath)
                for model in structure:
                    for chain in model:
                        sequence = []
                        # Filter for standard amino acids to form the protein sequence
                        for residue in chain.get_residues():
                            if Polypeptide.is_aa(residue, standard=True):
                                res_name = residue.get_resname()
                                # Use a dictionary lookup which is more robust across Biopython versions
                                # Convert residue name to title case to match dictionary keys (e.g., 'Ala', 'Pro')
                                sequence.append(protein_letters_3to1.get(res_name.title(), 'X'))
                        
                        if sequence:
                            # FASTA header format: >PDB_ID|Chain_ID
                            header = f">{pdb_id}|{chain.id}"
                            f_out.write(header + "\n")
                            
                            seq_str = "".join(sequence)
                            # Write sequence, wrapping every 80 characters for standard FASTA format
                            for j in range(0, len(seq_str), 80):
                                f_out.write(seq_str[j:j+80] + "\n")
                            processed_chains += 1

            except Exception as e:
                print(f"\nCould not process file {filename}: {e}")

    sys.stdout.write("\n") # Move to the next line after progress bar
    print(f"Extraction complete.")
    print(f"Processed {processed_chains} protein chains from {total_files} files.")
    print(f"All sequences saved to: {output_fasta}")

if __name__ == '__main__':
    import argparse

    # Setup command-line argument parsing
    parser = argparse.ArgumentParser(description='Extract protein sequences from PDB files into a FASTA file.')
    
    # Default paths based on project structure
    project_root = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
    default_pdb_dir = os.path.join(project_root, 'data', 'pretrain_graph', 'minimized')
    default_output_fasta = os.path.join(project_root, 'data', 'pretrain_graph', 'protein_sequences.fasta')

    parser.add_argument('--pdb_dir', type=str, default=default_pdb_dir,
                        help=f'Absolute path to the directory containing PDB/CIF files. Defaults to: {default_pdb_dir}')
    parser.add_argument('--output_fasta', type=str, default=default_output_fasta,
                        help=f'Absolute path for the output FASTA file. Defaults to: {default_output_fasta}')
    
    args = parser.parse_args()

    # Execute the extraction function with provided arguments
    extract_protein_sequences(args.pdb_dir, args.output_fasta)
