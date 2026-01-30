@echo off
REM ===================================================================
REM AptaGen-3D Finetune Data Processing Pipeline
REM ===================================================================

echo ========================================
echo Starting Finetune Data Processing
echo ========================================

REM Activate conda environment
call conda activate aptagen3d

REM Set input paths
set COMPLEX_DIR=data\finetune\finetune_dataset_pass
set PROTEIN_DIR=data\finetune\protein_structures
set CSV_FILE=data\finetune\unified_aptamers_with_uniprot_verified_updated_v6.csv

REM Set output paths
set OUTPUT_ROOT=data\finetune\processed
set CLEANED_DIR=%OUTPUT_ROOT%\cleaned_proteins
set MINIMIZED_DIR=%OUTPUT_ROOT%\minimized_proteins
set INTERFACE_DIR=%OUTPUT_ROOT%\interface_fragments
set GRAPHS_DIR=%OUTPUT_ROOT%\graphs
set ESM2_DIR=%OUTPUT_ROOT%\esm2
set FINAL_DIR=%OUTPUT_ROOT%\final_graphs
set MAPPING_CSV=%OUTPUT_ROOT%\finetune_metadata_mapping.csv

set SCRIPT_DIR=scripts\finetune

REM Create output directories
if not exist "%OUTPUT_ROOT%" mkdir "%OUTPUT_ROOT%"

echo.
echo [1/6] Creating Metadata Mapping...
python %SCRIPT_DIR%\00_create_metadata.py --complex_dir %COMPLEX_DIR% --protein_dir %PROTEIN_DIR% --aptamer_csv %CSV_FILE% --output_csv %MAPPING_CSV%
if %errorlevel% neq 0 exit /b 1

echo.
echo [2/6] Cleaning Proteins...
python %SCRIPT_DIR%\01_clean_proteins.py --input_dir %PROTEIN_DIR% --output_dir %CLEANED_DIR% --workers 8
if %errorlevel% neq 0 exit /b 1

echo.
echo [3/6] Minimizing Proteins...
python %SCRIPT_DIR%\02_minimize_proteins.py --input_dir %CLEANED_DIR% --output_dir %MINIMIZED_DIR% --workers 8
if %errorlevel% neq 0 exit /b 1

echo.
echo [4/6] Extracting Interfaces...
python %SCRIPT_DIR%\03_extract_interface.py --minimized_dir %MINIMIZED_DIR% --mapping_csv %MAPPING_CSV% --complex_dir %COMPLEX_DIR% --output_dir %INTERFACE_DIR% --workers 8
if %errorlevel% neq 0 exit /b 1

echo.
echo [5/6] Extracting Physical Features...
python %SCRIPT_DIR%\04_extract_features.py --input_dir %INTERFACE_DIR% --output_dir %GRAPHS_DIR% --apbs_exe "C:\Users\User\Desktop\mLab\code\project\APBS-3.0.0_Windows\bin\apbs.exe" --workers 4
if %errorlevel% neq 0 exit /b 1

echo.
echo [6/6] Generating and Integrating ESM-2...
python %SCRIPT_DIR%\05_generate_esm2.py --mapping_csv %MAPPING_CSV% --minimized_dir %MINIMIZED_DIR% --output_dir %ESM2_DIR%
if %errorlevel% neq 0 exit /b 1

python %SCRIPT_DIR%\06_integrate_features.py --graph_dir %GRAPHS_DIR%\graphs --esm2_dir %ESM2_DIR% --interface_dir %INTERFACE_DIR% --protein_dir %PROTEIN_DIR% --complex_dir %COMPLEX_DIR% --minimized_dir %MINIMIZED_DIR% --output_dir %FINAL_DIR%
if %errorlevel% neq 0 exit /b 1

echo.
echo ========================================
echo Finetune Data Processing Complete!
echo ========================================
echo Output directory: %FINAL_DIR%
pause
