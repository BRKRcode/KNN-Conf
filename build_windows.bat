@echo off
setlocal

cd /d "%~dp0"
if errorlevel 1 (
    echo ERROR: Could not change to the application folder.
    exit /b 1
)

python -c "import PyInstaller, brukeropus" >nul 2>nul
if errorlevel 1 (
    echo ERROR: This build needs PyInstaller and brukeropus installed for Python.
    echo Install them with: python -m pip install pyinstaller brukeropus
    exit /b 1
)

python -m PyInstaller ^
    --noconfirm ^
    --clean ^
    --onefile ^
    --windowed ^
    --name KNNconf ^
    --collect-all brukeropus ^
    --distpath dist ^
    --workpath build ^
    --specpath build ^
    KNNconf.py

if errorlevel 1 (
    echo ERROR: Build failed. Review the PyInstaller output above.
    exit /b 1
)

echo.
echo Build complete: "%~dp0dist\KNNconf.exe"
endlocal
