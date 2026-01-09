import os
import subprocess
import argparse
import sys
from pathlib import Path
import time

def run_command(command, description):
    print(f"\n>>> Step: {description}")
    print(f"Executing: {' '.join(command)}")
    start_time = time.time()
    result = subprocess.run(command, capture_output=False, text=True)
    duration = time.time() - start_time
    if result.returncode != 0:
        print(f"Error in {description}. Exit code: {result.returncode}")
        sys.exit(1)
    print(f"Completed {description} in {duration:.2f} seconds.")

def main():
    parser = argparse.ArgumentParser(description="AptaGen-3D Finetune Data Pipeline")
    parser.add_argument("--raw_complex_dir", default="data/finetune/finetune_dataset_pass", help="Directory with AF3 .cif files")
    parser.add_argument("--raw_protein_dir", default="data/finetune/protein_structures", help="Directory with protein .pdb files")
    parser.add_argument("--output_dir", default="data/finetune/processed", help="Base output directory")
    parser.add_argument("--apbs_path", default="C:\\Users\\User\\Desktop\\mLab\\code\\project\\APBS-3.0.0_Windows\\bin\\apbs.exe", help="Path to apbs.exe")
    parser.add_argument("--workers", type=int, default=8, help="Number of parallel workers")
    parser.add_argument("--device", default="cuda", help="Device for ESM-2 (cuda/cpu)")
    args = parser.parse_args()

    # Define paths
    mapping_csv = os.path.join(args.output_dir, "finetune_metadata_mapping.csv")
    cleaned_dir = os.path.join(args.output_dir, "cleaned_proteins")
    minimized_dir = os.path.join(args.output_dir, "minimized_proteins")
    interface_dir = os.path.join(args.output_dir, "interfaces")
    struct_feat_dir = os.path.join(args.output_dir, "structural_features")
    esm2_dir = os.path.join(args.output_dir, "esm2")
    final_dir = os.path.join(args.output_dir, "final_graphs")

    # Step 0: Create Metadata Mapping
    run_command([
        "python", "scripts/finetune/00_create_metadata.py",
        "--complex_dir", args.raw_complex_dir,
        "--protein_dir", args.raw_protein_dir,
        "--output_csv", mapping_csv
    ], "Step 0: Creating Metadata Mapping")

    # Step 1: Prep Proteins (Clean + Fix)
    run_command([
        "python", "scripts/finetune/01_clean_proteins.py", 
        "--input_dir", args.raw_protein_dir,
        "--output_dir", cleaned_dir,
        "--workers", str(args.workers)
    ], "Step 1: Cleaning Proteins (PDBFixer)")

    # Step 2: Minimize Proteins
    run_command([
        "python", "scripts/finetune/02_minimize_proteins.py", 
        "--input_dir", cleaned_dir,
        "--output_dir", minimized_dir,
        "--workers", str(args.workers)
    ], "Step 2: Minimizing Proteins (OpenMM)")

    # Step 3: Extract Interfaces
    run_command([
        "python", "scripts/finetune/03_extract_interface.py", 
        "--mapping_csv", mapping_csv,
        "--complex_dir", args.raw_complex_dir,
        "--minimized_dir", minimized_dir,
        "--output_dir", interface_dir,
        "--workers", str(args.workers)
    ], "Step 3: Extracting Interface Fragments")

    # Step 4: Physical Features
    run_command([
        "python", "scripts/finetune/04_extract_features.py", 
        "--input_dir", interface_dir,
        "--output_dir", struct_feat_dir,
        "--apbs_exe", args.apbs_path,
        "--workers", str(args.workers)
    ], "Step 4: Extracting Structural Features (APBS/SASA)")

    # Step 5: ESM-2 Generation
    run_command([
        "python", "scripts/finetune/05_generate_esm2.py", 
        "--mapping_csv", mapping_csv,
        "--minimized_dir", minimized_dir,
        "--complex_dir", args.raw_complex_dir,
        "--output_dir", esm2_dir,
        "--device", args.device,
        "--model", "esm2_t30_150M_UR50D"
    ], "Step 5: Generating ESM-2 Embeddings")

    # Step 6: Final Integration
    run_command([
        "python", "scripts/finetune/06_integrate_features.py", 
        "--graph_dir", os.path.join(struct_feat_dir, "graphs"),
        "--esm2_dir", esm2_dir,
        "--interface_dir", interface_dir,
        "--protein_dir", args.raw_protein_dir,
        "--complex_dir", args.raw_complex_dir,
        "--minimized_dir", minimized_dir,
        "--output_dir", final_dir
    ], "Step 6: Final Integration into Training Graphs")

    print("\n>>> Pipeline Successful! Final graphs are in:", final_dir)

if __name__ == "__main__":
    main()
