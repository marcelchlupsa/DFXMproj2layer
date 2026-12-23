@echo off
setlocal
cd /d "%~dp0" || exit /b 1
echo Starting S05. Keep this window open while using the workbench.
".venv-darling\Scripts\python.exe" -I -B experiments\sudoku_workbench.py --s05 --open %*
if errorlevel 1 (
    pause
    exit /b 1
)
