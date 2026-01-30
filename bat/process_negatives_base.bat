@echo off
REM ===================================================================
REM Base Processing for Negative Samples (Clean & Minimize)
REM ===================================================================

set SCRIPT_DIR=scripts\finetune
set INPUT_DIR=data\finetune\negatives\raw_pdbs
set OUTPUT_DIR=data\finetune\negatives\processed

if not exist "%OUTPUT_DIR%\cleaned" mkdir "%OUTPUT_DIR%\cleaned"
if not exist "%OUTPUT_DIR%\minimized" mkdir "%OUTPUT_DIR%\minimized"

echo [1/2] Cleaning Negative Proteins...
python %SCRIPT_DIR%\01_clean_proteins.py --input_dir %INPUT_DIR% --output_dir %OUTPUT_DIR%\cleaned --workers 4

echo.

echo [2/2] Minimizing Negative Proteins...
python %SCRIPT_DIR%\02_minimize_proteins.py --input_dir %OUTPUT_DIR%\cleaned --output_dir %OUTPUT_DIR%\minimized --workers 4

echo.

echo Done.
pause
