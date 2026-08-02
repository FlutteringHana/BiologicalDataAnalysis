@echo off
setlocal
cd /d "%~dp0"
set "PYTHONPATH=%CD%\src"
".conda\bioinfo\python.exe" -m ncbi_downloader metadata --config config.toml
endlocal
