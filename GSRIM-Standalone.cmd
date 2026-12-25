@echo off
cd /d "%~dp0"
if not exist ".venv\Scripts\pythonw.exe" (
  echo GSRIM Python environment missing. See README.md.
  pause
  exit /b 1
)
".venv\Scripts\python.exe" -c "import importlib.util,sys; sys.exit(0 if all(importlib.util.find_spec(n) is not None for n in ('numpy','scipy','cupy','PySide6')) else 1)"
if errorlevel 1 (
  echo GSRIM desktop dependencies missing. See README.md.
  pause
  exit /b 1
)
start "" ".venv\Scripts\pythonw.exe" -m gsrim.desktop
