@echo off
rem Start Scotland Yard on Windows: http://127.0.0.1:5050
cd /d "%~dp0"
if not exist .venv\ready (
  python -m venv .venv || exit /b 1
  .venv\Scripts\pip install -q -r requirements.txt || exit /b 1
  echo ok> .venv\ready
)
.venv\Scripts\python server.py --open %*
