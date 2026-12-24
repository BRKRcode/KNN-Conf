@echo off
setlocal

cd /d "%~dp0"
if errorlevel 1 (
    echo ERROR: Could not change to the application folder.
    exit /b 1
)

python -m pip install pyinstaller brukeropus
if errorlevel 1 (
    echo ERROR: Could not install PyInstaller and brukeropus.
    exit /b 1
)

python -c "import PyInstaller, brukeropus" >nul 2>nul
if errorlevel 1 (
    echo ERROR: PyInstaller or brukeropus could not be imported after installation.
    exit /b 1
)

set "DESKTOP="
for /f "usebackq delims=" %%D in (`powershell -NoProfile -Command "[Environment]::GetFolderPath('Desktop')"`) do set "DESKTOP=%%D"
if not defined DESKTOP (
    echo ERROR: Could not determine the current user's Desktop folder.
    exit /b 1
)
if not exist "%DESKTOP%\" (
    echo ERROR: Desktop folder does not exist: "%DESKTOP%"
    exit /b 1
)

python -m PyInstaller ^
    --noconfirm ^
    --clean ^
    --onefile ^
    --windowed ^
    --name KNNconf ^
    --collect-all brukeropus ^
    --distpath "%DESKTOP%" ^
    --workpath build ^
    --specpath build ^
    KNNconf.py

if errorlevel 1 (
    echo ERROR: Build failed. Review the PyInstaller output above.
    exit /b 1
)

echo.
echo Build complete: "%DESKTOP%\KNNconf.exe"
endlocal
