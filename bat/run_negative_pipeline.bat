@echo off
REM ===================================================================
REM AptaGen-3D Negative Data Pipeline (FULL RESTART - Patches)
REM ===================================================================

echo ========================================
echo Starting Full Negative Data Pipeline
echo ========================================

call conda activate aptagen3d

set BASE_DIR=data\finetune\negatives
set RAW_DIR=%BASE_DIR%\raw_pdbs
set PROC_DIR=%BASE_DIR%\processed
set MAPPING_CSV=%BASE_DIR%\negative_metadata.csv
set SCRIPT_DIR=scripts\finetune

REM Ensure directories exist
if not exist "%PROC_DIR%\cleaned" mkdir "%PROC_DIR%\cleaned"
if not exist "%PROC_DIR%\minimized" mkdir "%PROC_DIR%\minimized"
if not exist "%PROC_DIR%\interfaces" mkdir "%PROC_DIR%\interfaces"
if not exist "%PROC_DIR%\graphs" mkdir "%PROC_DIR%\graphs"
if not exist "%PROC_DIR%\esm2" mkdir "%PROC_DIR%\esm2"
if not exist "%PROC_DIR%\final_graphs" mkdir "%PROC_DIR%\final_graphs"

echo.
echo [1/6] Cleaning Negative Proteins...
python %SCRIPT_DIR%\01_clean_proteins.py --input_dir %RAW_DIR% --output_dir %PROC_DIR%\cleaned --workers 4
if %errorlevel% neq 0 exit /b 1

echo.
echo [2/6] Minimizing Negative Proteins...
python %SCRIPT_DIR%\02_minimize_proteins.py --input_dir %PROC_DIR%\cleaned --output_dir %PROC_DIR%\minimized --workers 4
if %errorlevel% neq 0 exit /b 1

echo.
echo [3/6] Extracting Pockets or Random Patches (Whole Residue)...
python scripts\finetune\negatives\extract_negative_pockets.py --input_dir %PROC_DIR%\minimized --output_dir %PROC_DIR%\interfaces
if %errorlevel% neq 0 exit /b 1

echo.
echo [4/6] Extracting Physical Features...
python %SCRIPT_DIR%\04_extract_features.py --input_dir %PROC_DIR%\interfaces --output_dir %PROC_DIR%\graphs --apbs_exe "C:\Users\User\Desktop\mLab\code\project\APBS-3.0.0_Windows\bin\apbs.exe" --workers 4
if %errorlevel% neq 0 exit /b 1

echo.
echo [5/6] Ensuring ESM-2 Embeddings...
python %SCRIPT_DIR%\05_generate_esm2.py --mapping_csv %MAPPING_CSV% --minimized_dir %PROC_DIR%\minimized --output_dir %PROC_DIR%\esm2
if %errorlevel% neq 0 exit /b 1

echo.
echo [6/6] Final Integration...
python %SCRIPT_DIR%\06_integrate_features.py --graph_dir %PROC_DIR%\graphs\graphs --esm2_dir %PROC_DIR%\esm2 --interface_dir %PROC_DIR%\interfaces --protein_dir %RAW_DIR% --complex_dir %RAW_DIR% --minimized_dir %PROC_DIR%\minimized --output_dir %PROC_DIR%\final_graphs
if %errorlevel% neq 0 exit /b 1

echo.
echo ========================================
echo Negative Pipeline Complete! 
echo Check: %PROC_DIR%\final_graphs
pause
