from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
import csv
import time
from pathlib import Path
from collections import Counter

# ============================================================
# 06. INVENTARIO DE CODIGOS CIE-10 OBSERVADOS
# ============================================================

root = F20_ROOT
destino = F20_OUTPUT

origen = destino / "F20_diagnosticos_unicos_python.csv"
salida = destino / "F20_catalogo_codigos_python.csv"

inicio = time.time()

frecuencia_total = Counter()
frecuencia_principal = Counter()
frecuencia_secundaria = Counter()
frecuencia_ambas = Counter()

# 1. Inventario diagnostico

with origen.open(
    "r", encoding="utf-8-sig", newline=""
) as f:

    for fila in csv.DictReader(f):

        codigo = fila["diagnostico"]

        principal = int(fila["es_principal"])
        secundario = int(fila["es_secundario"])

        frecuencia_total[codigo] += 1

        frecuencia_principal[codigo] += principal
        frecuencia_secundaria[codigo] += secundario

        if principal and secundario:

            frecuencia_ambas[codigo] += 1

# 2. Exportacion del catalogo

with salida.open(
    "w", encoding="utf-8", newline=""
) as f:

    escritor = csv.writer(f)

    escritor.writerow([
        "codigo",
        "frecuencia_total",
        "frecuencia_principal",
        "frecuencia_secundaria",
        "frecuencia_ambas"
    ])

    for codigo in sorted(frecuencia_total):

        escritor.writerow([
            codigo,
            frecuencia_total[codigo],
            frecuencia_principal[codigo],
            frecuencia_secundaria[codigo],
            frecuencia_ambas[codigo]
        ])

# 3. Resultados

print("=" * 60)
print("CATALOGO DE CODIGOS OBSERVADOS")
print("=" * 60)

print(
    "Codigos CIE-10 distintos:",
    len(frecuencia_total)
)

print(
    "Total de diagnosticos:",
    sum(frecuencia_total.values())
)

print("\n20 CODIGOS MAS FRECUENTES")

for codigo, frecuencia in frecuencia_total.most_common(20):

    print(
        codigo,
        frecuencia,
        frecuencia_principal[codigo],
        frecuencia_secundaria[codigo],
        frecuencia_ambas[codigo]
    )

print(f"\nTiempo: {time.time() - inicio:.2f} segundos")
print("Archivo generado:", salida)
