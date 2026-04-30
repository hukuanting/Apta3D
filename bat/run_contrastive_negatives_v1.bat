@echo off
REM ===================================================================
REM AptaGen-3D Contrastive Hard Negative Generation (Pocket-based)
REM ===================================================================

echo ========================================
echo Starting Contrastive Negative Generation
echo ========================================

REM Activate conda environment
call conda activate aptagen3d

set SCRIPT=scripts\finetune\13_generate_contrastive_negatives.py

python %SCRIPT% ^
  --mapping_csv data\finetune\processed\finetune_metadata_mapping.csv ^
  --minimized_dir data\finetune\processed\minimized_proteins ^
  --protein_dir data\finetune\protein_structures ^
  --af3_complex_dir data\finetune\af3_complexes ^
  --interface_dir data\finetune\processed\interface_fragments ^
  --esm2_dir data\finetune\processed\esm2 ^
  --output_root data\finetune\processed\contrastive_v1 ^
  --apbs_exe "C:\Users\User\Desktop\mLab\code\project\APBS-3.0.0_Windows\bin\apbs.exe" ^
  --min_alpha_spheres 20 ^
  --max_negatives 10 ^
  --exclude_radius 5 ^
  --slice_radius 15 ^
  --min_solvent_access 0.45 ^
  --pocket_top_k 20 ^
  --sasa_threshold 5 ^
  --top_electro 5 ^
  --top_hydro 5 ^
  --min_center_dist 8 ^
  --workers 16 ^
  --only_missing

if %errorlevel% neq 0 exit /b 1

echo.
echo ========================================
echo Contrastive Negative Generation Complete!
echo ========================================

echo Manifest: data\finetune\processed\contrastive_v1\contrastive_manifest.csv
pause
