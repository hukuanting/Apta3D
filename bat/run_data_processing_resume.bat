@echo off
chcp 65001 >nul
REM ===================================================================
REM 新版測試流程 - 全蛋白最小化策略
REM ===================================================================

echo ========================================
echo 開始執行新版測試流程 (所有樣本)
echo ========================================

REM 激活 conda 環境
call conda activate aptagen3d

REM 設置路徑
set INPUT_DIR=data\pdb_complexes
set OUTPUT_DIR=data\pretrain
set SCRIPT_DIR=scripts\feature_extraction

REM 清理舊輸出
if not exist "%OUTPUT_DIR%" mkdir "%OUTPUT_DIR%"

REM 00. 提取 DNA
echo.
echo [0/6] 提取 DNA 序列 (已跳過: 使用現有)
REM python %SCRIPT_DIR%\00_extract_DNA.py --input_dir %INPUT_DIR% --output_csv %OUTPUT_DIR%\dna_sequences.csv
if %errorlevel% neq 0 (
    echo ERROR: 腳本 00 失敗
    pause
    exit /b 1
)

REM 01. 清理全蛋白
echo.
echo [1/6] 清理全蛋白結構 (已跳過: 使用現有)
REM python %SCRIPT_DIR%\01_clean.py --input_dir %INPUT_DIR% --output_dir %OUTPUT_DIR%\cleaned_proteins --workers 20
if %errorlevel% neq 0 (
    echo ERROR: 腳本 01 失敗
    pause
    exit /b 1
)

REM 02. 能量最小化 (全蛋白)
echo.
echo [2/6] 全蛋白能量最小化 (已跳過: 使用現有)
REM python %SCRIPT_DIR%\02_minimized.py --input_dir %OUTPUT_DIR%\cleaned_proteins --output_dir %OUTPUT_DIR%\minimized_proteins --workers 16
if %errorlevel% neq 0 (
    echo ERROR: 腳本 02 失敗
    pause
    exit /b 1
)

REM 03. 提取接口 (從最小化結構)
echo.
echo [3/6] 提取接口片段...
python %SCRIPT_DIR%\03_interface.py --raw_dir %INPUT_DIR% --minimized_dir %OUTPUT_DIR%\minimized_proteins --dna_csv %OUTPUT_DIR%\dna_sequences.csv --output_dir %OUTPUT_DIR%\interface_fragments --cutoff 15.0 --workers 16
if %errorlevel% neq 0 (
    echo ERROR: 腳本 03 失敗
    pause
    exit /b 1
)

REM 04. 特徵提取
echo.
echo [4/6] 特徵提取...
python %SCRIPT_DIR%\04_features.py --input_dir %OUTPUT_DIR%\interface_fragments --output_dir %OUTPUT_DIR% --apbs_exe "c:\Users\User\Desktop\mLab\code\project\APBS-3.0.0_Windows\bin\apbs.exe" --workers 16
if %errorlevel% neq 0 (
    echo ERROR: 腳本 04 失敗
    pause
    exit /b 1
)

REM 05. 生成 ESM-2
echo.
echo [5/6] 生成 ESM-2 Embeddings...
python %SCRIPT_DIR%\generate_esm_embeddings.py --input_dir %OUTPUT_DIR%\minimized_proteins --output_dir %OUTPUT_DIR%\esm2 --device cuda
if %errorlevel% neq 0 (
    echo ERROR: 腳本 05 失敗
    pause
    exit /b 1
)

REM 06. 整合 ESM-2
echo.
echo [6/6] 整合 ESM-2 與物理特徵...
python %SCRIPT_DIR%\05_integrate_esm2.py --graph_dir %OUTPUT_DIR%\graphs --interface_dir %OUTPUT_DIR%\interface_fragments --minimized_dir %OUTPUT_DIR%\minimized_proteins --esm2_dir %OUTPUT_DIR%\esm2 --output_dir %OUTPUT_DIR%\final_graphs
if %errorlevel% neq 0 (
    echo ERROR: 腳本 06 失敗
    pause
    exit /b 1
)

echo.
echo ========================================
echo 新版流程測試完成！
echo ========================================
echo 輸出目錄: %OUTPUT_DIR%\final_graphs
pause
