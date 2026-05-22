@echo off
setlocal
echo [INFO] Starting AptaGen-3D UI...
echo [INFO] Using environment at: C:\Users\User\.conda\envs\aptagen3d

set PYTHON_EXE=C:\Users\User\.conda\envs\aptagen3d\python.exe

if not exist "%PYTHON_EXE%" (
    echo [ERROR] Python executable not found at %PYTHON_EXE%
    echo Please check if the 'aptagen3d' environment is installed correctly.
    pause
    exit /b 1
)

echo [INFO] Launching Streamlit...
"%PYTHON_EXE%" -m streamlit run app.py --server.port 8501

if %errorlevel% neq 0 (
    echo.
    echo [ERROR] Streamlit failed to start.
    pause
)

endlocal
