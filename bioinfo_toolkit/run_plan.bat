@echo off
setlocal
cd /d "%~dp0"
set "PYTHONPATH=%CD%\src"
python -m ncbi_downloader plan --config config.toml
endlocal
