@echo off
REM Build FragmentMapper standalone folder, portable .zip, and Setup.exe on Windows.
setlocal
cd /d "%~dp0\.."

set VERSION=0.1.0
set PY=python
if exist ".venv\Scripts\python.exe" set PY=.venv\Scripts\python.exe

echo ==^> Generating application icons...
"%PY%" packaging\make_icons.py

echo ==^> Ensuring PyInstaller is installed...
"%PY%" -m pip install -q "pyinstaller>=6.6" pillow

echo ==^> Building FragmentMapper standalone application...
"%PY%" -m PyInstaller packaging\fragmentmapper.spec --noconfirm --clean

where iscc >nul 2>nul
if %ERRORLEVEL%==0 (
    echo ==^> Building Inno Setup Windows installer...
    iscc packaging\installer.iss
    echo ==^> Created dist\FragmentMapper-%VERSION%-Setup.exe
) else (
    echo ==^> Inno Setup ^(iscc^) not found; creating portable ZIP archive...
    powershell -Command "Compress-Archive -Path 'dist\FragmentMapper\*' -DestinationPath 'dist\FragmentMapper-%VERSION%-Windows-Portable.zip' -Force"
    echo ==^> Created dist\FragmentMapper-%VERSION%-Windows-Portable.zip
)
endlocal
