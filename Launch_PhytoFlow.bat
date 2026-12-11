@echo off
setlocal
cd /d "%~dp0"
if exist ".venv\Scripts\pythonw.exe" (
    start "" ".venv\Scripts\pythonw.exe" -m phytoflow.main
    exit /b 0
)
if exist ".venv\Scripts\python.exe" (
    ".venv\Scripts\python.exe" -m phytoflow.main
    if errorlevel 1 pause
    exit /b %errorlevel%
)
python -m phytoflow.main
if errorlevel 1 pause

