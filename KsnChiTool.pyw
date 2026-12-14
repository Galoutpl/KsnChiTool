# Doble clic para abrir KsnChiTool sin consola (requiere Python instalado).
import os, sys
os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.getcwd())
from ksn_chi_gui import KsnChiApp
KsnChiApp().mainloop()
