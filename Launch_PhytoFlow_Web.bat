@echo off
setlocal
cd /d "%~dp0"
if exist ".venv\Scripts\python.exe" (
    ".venv\Scripts\python.exe" -m phytoflow.main --web
) else (
    python -m phytoflow.main --web
)
if errorlevel 1 pause
