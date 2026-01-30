@echo off
chcp 65001 >nul
REM ===================================================================
REM AptaGen-3D Pre-training Script
REM ===================================================================

echo ========================================
echo Starting AptaGen-3D Pre-training
echo ========================================

REM Activate conda environment
call conda activate aptagen3d

REM Set paths
set GRAPH_DIR=data\pretrain\final_graphs
set DNA_CSV=data\pretrain\dna_sequences.csv
set OUTPUT_DIR=checkpoints\pretrain

REM Create output directory if it doesn't exist
if not exist "%OUTPUT_DIR%" mkdir "%OUTPUT_DIR%"

REM Run training
echo.
echo Running training script...
echo Output directory: %OUTPUT_DIR%
echo.

python scripts/modeling/pretrain/pretrain.py ^
    --graph_dir %GRAPH_DIR% ^
    --dna_csv %DNA_CSV% ^
    --output_dir %OUTPUT_DIR% ^
    --batch_size 1 ^
    --epochs 1000 ^
    --resume "%OUTPUT_DIR%\latest_model.pt"

if %errorlevel% neq 0 (
    echo.
    echo ERROR: Training failed or was interrupted.
    pause
    exit /b 1
)

echo.
echo ========================================
echo Pre-training completed successfully!
echo ========================================
pause
