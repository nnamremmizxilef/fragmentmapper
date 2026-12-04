@echo off
REM Build FragmentMapper standalone folder, portable .zip, and Setup.exe on Windows.
setlocal
cd /d "%~dp0\.."

set VERSION=0.1.2
set PY=python
if exist ".venv\Scripts\python.exe" (
    set PY=.venv\Scripts\python.exe
) else (
    where python >nul 2>nul || set PY=py -3
)

echo ==^> Ensuring dependencies and PyInstaller are installed...
%PY% -m pip install -q -r requirements.txt "pyinstaller>=6.6" pillow

echo ==^> Generating application icons...
%PY% packaging\make_icons.py

echo ==^> Building FragmentMapper standalone application...
set PYINSTALLER_CONFIG_DIR=%CD%\build\.pyinstaller_cache
%PY% -m PyInstaller packaging\fragmentmapper.spec --noconfirm --clean

set ISCC_BIN=
where iscc >nul 2>nul && set ISCC_BIN=iscc
if "%ISCC_BIN%"=="" if exist "C:\Program Files (x86)\Inno Setup 6\ISCC.exe" set ISCC_BIN="C:\Program Files (x86)\Inno Setup 6\ISCC.exe"

if not "%ISCC_BIN%"=="" (
    echo ==^> Building Inno Setup Windows installer...
    %ISCC_BIN% packaging\installer.iss
    echo ==^> Created dist\FragmentMapper-%VERSION%-Setup.exe
) else (
    echo ==^> Inno Setup ^(iscc^) not found; creating portable ZIP archive...
    powershell -Command "Compress-Archive -Path 'dist\FragmentMapper\*' -DestinationPath 'dist\FragmentMapper-%VERSION%-Windows-Portable.zip' -Force"
    echo ==^> Created dist\FragmentMapper-%VERSION%-Windows-Portable.zip
)
endlocal
