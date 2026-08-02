@echo off
setlocal
cd /d "%~dp0"
set "PYTHONPATH=%CD%\src"
python -m ncbi_downloader all --config config.toml
endlocal
