@echo off
setlocal
setlocal EnableDelayedExpansion

cd /d "%~dp0"

if not exist ".\.venv\Scripts\python.exe" (
  echo [ERROR] Missing virtual environment: .venv
  echo Create it first, for example:
  echo   py -m venv .venv
  exit /b 1
)

echo [1/3] Installing/Updating PyInstaller...
".\.venv\Scripts\python.exe" -m pip install --upgrade pip pyinstaller
if errorlevel 1 exit /b 1

set "HIDDEN_IMPORTS="
for %%F in (*.py) do (
  if /I not "%%~nF"=="__init__" (
    set "HIDDEN_IMPORTS=!HIDDEN_IMPORTS! --hidden-import %%~nF"
  )
)

echo [2/3] Building DSIDES.exe from dsides_app.py with all local modules ...
".\.venv\Scripts\python.exe" -m PyInstaller ^
  --noconfirm --clean --onefile --console ^
  --name DSIDES ^
  !HIDDEN_IMPORTS! ^
  dsides_app.py
if errorlevel 1 exit /b 1

echo [3/3] Done.
echo EXE: %CD%\dist\DSIDES.exe
if exist ".\dist\DSIDES.exe" (
  start "" explorer "%CD%\dist"
)
echo.
echo Run examples:
echo   dist\DSIDES.exe
echo   dist\DSIDES.exe alp --output ALPOUT.DAT
echo   dist\DSIDES.exe export --ppc ALPPPC.DAT --ppi ALPPPI.DAT --out ALPEXP.DAT
echo   dist\DSIDES.exe select --input selinp.json

pause
exit /b 0
