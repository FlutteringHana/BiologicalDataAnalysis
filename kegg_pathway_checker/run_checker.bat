@echo off
setlocal
cd /d "%~dp0"

if not exist config.json (
  echo config.json not found. Creating it from config.example.json...
  copy config.example.json config.json >nul
  echo Please edit config.json first, especially column names or column numbers.
  pause
  exit /b 1
)

python pathway_checker.py config.json
pause
