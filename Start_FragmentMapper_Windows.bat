@echo off
REM Double-click launcher for Windows: creates local .venv on first run and opens FragmentMapper.
cd /d "%~dp0"

if not exist ".venv\Scripts\pythonw.exe" (
    echo First-time setup: installing FragmentMapper dependencies...
    python -m venv .venv
    .venv\Scripts\pip install --upgrade pip
    .venv\Scripts\pip install -r requirements.txt
)

start "" ".venv\Scripts\pythonw.exe" -m fragmentmapper
