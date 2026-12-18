@echo off
cd /d "%~dp0"
if not exist .venv (
  py -3.13 -m venv .venv || python -m venv .venv
  .venv\Scripts\python -m pip install -r requirements.txt
)
.venv\Scripts\python run_all.py %*
pause
