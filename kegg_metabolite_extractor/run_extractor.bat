@echo off
setlocal
cd /d "%~dp0"

if not exist config.json (
  echo config.json not found. Creating it from config.example.json...
  copy config.example.json config.json >nul
  echo Please edit config.json if you want to use your own input files.
  pause
  exit /b 1
)

python extract_kegg_metabolites.py config.json
pause
