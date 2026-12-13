@echo off
setlocal
cd /d "%~dp0"
set "PYTHONPATH=%CD%\src;%PYTHONPATH%"
python -m virtualdelta4mc.gui
if errorlevel 1 pause

