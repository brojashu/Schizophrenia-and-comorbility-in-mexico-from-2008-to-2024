from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
import sys
import platform
import shutil
from pathlib import Path

root = F20_ROOT

print("Python:", sys.version)
print("Sistema operativo:", platform.system())
print("Arquitectura:", platform.machine())
print("Espacio libre (GB):", round(shutil.disk_usage(root).free / 1024**3, 2))

archivos = [
    root / "base_egresos2008_2024.csv",
    root / "Base_Saeh_afecciones_2008_2024" / "afecciones_2008_2024.csv"
]

for archivo in archivos:
    if archivo.is_file():
        print("LOCALIZADO:", archivo.name)
        print("Tamaño (GB):", round(archivo.stat().st_size / 1024**3, 3))
    else:
        print("NO LOCALIZADO:", archivo)
