@echo off
REM ===================================================================
REM Hard Negative Data Pipeline (High Precision Version)
REM ===================================================================

echo ========================================
echo Starting Hard Negative Processing Pipeline
echo ========================================

call conda activate aptagen3d

REM Paths
set BASE_DIR=data\finetune\negatives_hard
set RAW_DIR=%BASE_DIR%\raw_pdbs
set PROC_DIR=%BASE_DIR%\processed
set MAPPING_CSV=data\finetune\negatives\hard_negatives.csv
set SCRIPT_DIR=scripts\finetune

REM Ensure directories
if not exist "%PROC_DIR%\cleaned" mkdir "%PROC_DIR%\cleaned"
if not exist "%PROC_DIR%\minimized" mkdir "%PROC_DIR%\minimized"
if not exist "%PROC_DIR%\interfaces" mkdir "%PROC_DIR%\interfaces"
if not exist "%PROC_DIR%\graphs" mkdir "%PROC_DIR%\graphs"
if not exist "%PROC_DIR%\esm2" mkdir "%PROC_DIR%\esm2"
if not exist "%PROC_DIR%\final_graphs" mkdir "%PROC_DIR%\final_graphs"

echo.
echo [1/6] Cleaning Proteins...
python %SCRIPT_DIR%\01_clean_proteins.py --input_dir %RAW_DIR% --output_dir %PROC_DIR%\cleaned --workers 4
if %errorlevel% neq 0 exit /b 1

echo.
echo [2/6] Minimizing...
python %SCRIPT_DIR%\02_minimize_proteins.py --input_dir %PROC_DIR%\cleaned --output_dir %PROC_DIR%\minimized --workers 4
if %errorlevel% neq 0 exit /b 1

echo.
echo [3/6] Extracting Pockets or Patches (15A Whole Residue)...
python scripts\finetune\negatives\extract_negative_pockets.py --input_dir %PROC_DIR%\minimized --output_dir %PROC_DIR%\interfaces
if %errorlevel% neq 0 exit /b 1

echo.
echo [4/6] Physical Features (APBS/SASA)...
python %SCRIPT_DIR%\04_extract_features.py --input_dir %PROC_DIR%\interfaces --output_dir %PROC_DIR%\graphs --apbs_exe "C:\Users\User\Desktop\mLab\code\project\APBS-3.0.0_Windows\bin\apbs.exe" --workers 4
if %errorlevel% neq 0 exit /b 1

echo.
echo [5/6] Generating ESM-2 (Full Folder Scan)...
python -c "import pandas as pd; df=pd.read_csv(r'%MAPPING_CSV%'); df.rename(columns={'negative_uniprot_id':'uniprot_id', 'pdb_path':'protein_pdb_path'}, inplace=True); df['protein_exists']=True; df.to_csv(r'%PROC_DIR%\hard_negatives_adapted.csv', index=False)"

python %SCRIPT_DIR%\05_generate_esm2.py --mapping_csv %PROC_DIR%\hard_negatives_adapted.csv --minimized_dir %PROC_DIR%\minimized --output_dir %PROC_DIR%\esm2
if %errorlevel% neq 0 exit /b 1

echo.
echo [6/6] Final Integration...
python %SCRIPT_DIR%\06_integrate_features.py --graph_dir %PROC_DIR%\graphs\graphs --esm2_dir %PROC_DIR%\esm2 --interface_dir %PROC_DIR%\interfaces --protein_dir %RAW_DIR% --complex_dir %RAW_DIR% --minimized_dir %PROC_DIR%\minimized --output_dir %PROC_DIR%\final_graphs
if %errorlevel% neq 0 exit /b 1

echo.
echo ========================================
echo Hard Negative Pipeline Complete!
echo Final graphs in: %PROC_DIR%\final_graphs
pause