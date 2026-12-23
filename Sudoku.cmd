@echo off
cd /d "%~dp0" || exit /b 1
".venv-darling\Scripts\python.exe" -I -B experiments\sudoku_workbench.py --open --port 0
if errorlevel 1 pause
