@echo off
REM Double-click launcher for Windows: creates local .venv on first run and opens FragmentMapper.
cd /d "%~dp0"

if not exist ".venv\Scripts\pythonw.exe" (
    echo First-time setup: installing FragmentMapper dependencies...
    where python >nul 2>nul
    if %ERRORLEVEL%==0 (
        python -m venv .venv
    ) else (
        py -3 -m venv .venv
    )
    .venv\Scripts\python.exe -m pip install --upgrade pip
    .venv\Scripts\python.exe -m pip install -r requirements.txt
)

start "" ".venv\Scripts\pythonw.exe" -m fragmentmapper
