@echo off
REM ==== Construye KsnChiTool.exe (modo --onedir) ====
REM Ejecutar en la carpeta del proyecto, con Python instalado. Poner escudo.png en esta carpeta.
REM Opciones para reducir falsos positivos del antivirus:
REM   --onedir (no --onefile), --noupx (sin compresion UPX), --clean, y datos de version del archivo.
python -m pip install -r requirements.txt
set EXTRA=
if exist escudo.png set EXTRA=--add-data "escudo.png;."
if not exist escudo.png echo AVISO: no hay escudo.png; se creara sin escudo.
python -m PyInstaller --noconfirm --clean --onedir --windowed --noupx --name KsnChiTool ^
  --version-file version_info.txt ^
  --collect-all rasterio --collect-all pyproj ^
  --hidden-import shapefile --hidden-import openpyxl --hidden-import PIL._tkinter_finder ^
  --hidden-import matplotlib.backends.backend_tkagg ^
  %EXTRA% ksn_chi_gui.py
echo.
echo Listo: el ejecutable esta en dist\KsnChiTool\KsnChiTool.exe
pause
