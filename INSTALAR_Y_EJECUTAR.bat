@echo off
REM ============================================================
REM  KsnChiTool - ALTERNATIVA SIN .EXE (no la toca el antivirus)
REM  Primera vez: crea un entorno e instala las librerias (internet).
REM  Siguientes veces: abre el programa directamente.
REM  Requiere Python 3 (64 bits) instalado; marque "Add Python to PATH".
REM ============================================================
setlocal
cd /d "%~dp0"
if not exist .venv\ok.txt (
  echo Primera ejecucion: instalando librerias, puede tardar unos minutos...
  python -m venv .venv
  if errorlevel 1 (echo ERROR: Python no esta instalado o no esta en PATH. & pause & exit /b 1)
  call .venv\Scripts\activate.bat
  python -m pip install --upgrade pip
  python -m pip install numpy scipy rasterio pyshp pandas openpyxl matplotlib pillow
  if errorlevel 1 (echo ERROR en la instalacion. & pause & exit /b 1)
  echo ok> .venv\ok.txt
)
start "" .venv\Scripts\pythonw.exe KsnChiTool.pyw
