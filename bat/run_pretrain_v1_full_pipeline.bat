@echo off
setlocal
cd /d "%~dp0"

echo [INFO] Starting pretrain_v1 full pipeline...
echo [INFO] Project root: %CD%

if /I "%1"=="conda" (
  echo [INFO] Running with conda env: aptagen3d
  shift
  conda run -n aptagen3d python scripts\pipelines\run_pretrain_v1_full_pipeline.py %*
) else (
  echo [INFO] Running with current python environment
  python scripts\pipelines\run_pretrain_v1_full_pipeline.py %*
)

if errorlevel 1 (
  echo [ERROR] Pipeline failed with code %errorlevel%
  exit /b %errorlevel%
)

echo [INFO] Pipeline finished successfully.
endlocal
