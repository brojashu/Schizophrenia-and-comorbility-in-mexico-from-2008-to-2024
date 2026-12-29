from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
import csv
import time
from pathlib import Path
from collections import Counter

# Rutas
root = F20_ROOT

origen = (
    root / "Base_Saeh_afecciones_2008_2024"
    / "afecciones_2008_2024.csv"
)

destino = F20_OUTPUT
destino.mkdir(exist_ok=True)

salida = destino / "F20_Afecciones_python.csv"
temporal = salida.with_suffix(".tmp")

# Contadores
total = 0
seleccionados = 0
sin_identificador = 0
egresos = set()
diagnosticos = Counter()
anios = Counter()

inicio = time.time()

print("Iniciando extraccion de diagnósticos F20...")

with origen.open("r", encoding="utf-8-sig", newline="") as f, \
     temporal.open("w", encoding="utf-8", newline="") as g:

    lector = csv.reader(f)
    escritor = csv.writer(g)

    encabezado = next(lector)
    escritor.writerow(encabezado)

    idx_afec = encabezado.index("afec")
    idx_id = encabezado.index("id_insp")
    idx_anio = encabezado.index("anio_base")

    for fila in lector:

        total += 1

        if len(fila) != len(encabezado):
            raise ValueError(f"Fila irregular: {total}")

        codigo = fila[idx_afec].strip().upper()

        if codigo.startswith("F20"):

            escritor.writerow(fila)
            seleccionados += 1

            identificador = fila[idx_id].strip()

            if identificador:
                egresos.add(identificador)
            else:
                sin_identificador += 1

            diagnosticos[codigo] += 1
            anios[fila[idx_anio]] += 1

        if total % 5_000_000 == 0:
            print(f"Registros procesados: {total:,}", flush=True)

temporal.replace(salida)

# Resultados
print("\nRESULTADOS DE LA EXTRACCION")
print("=" * 60)

print(f"Registros originales: {total:,}")
print(f"Diagnosticos secundarios F20: {seleccionados:,}")
print(f"Identificadores id_insp unicos: {len(egresos):,}")
print(f"Registros sin identificador: {sin_identificador:,}")

print("\nDISTRIBUCION POR CODIGO CIE-10")

for codigo, frecuencia in sorted(diagnosticos.items()):
    print(codigo, frecuencia)

print("\nDISTRIBUCION POR AÑO")

for anio, frecuencia in sorted(anios.items()):
    print(anio, frecuencia)

print(f"\nTiempo: {time.time() - inicio:.2f} segundos")
print("Archivo generado:", salida)
