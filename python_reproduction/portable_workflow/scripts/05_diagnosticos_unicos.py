from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
import csv
import time
from pathlib import Path
from collections import Counter

# ============================================================
# 05. CONSOLIDACION DE DIAGNOSTICOS UNICOS POR EGRESO
# SAEH Mexico, 2008-2024
# ============================================================

# 1. Rutas

root = F20_ROOT
destino = F20_OUTPUT

origen = destino / "F20_integrada_long_python.csv"

salida = destino / "F20_diagnosticos_unicos_python.csv"
temporal = salida.with_suffix(".tmp")

if not origen.is_file():
    raise FileNotFoundError(origen)

inicio = time.time()

# 2. Contadores

total = 0
diagnosticos = {}
ids_egresos = set()

# 3. Consolidacion por identificador y codigo CIE-10

with origen.open(
    "r", encoding="utf-8-sig", newline=""
) as f:

    for fila in csv.DictReader(f):

        total += 1

        identificador = fila["id_insp"].strip()
        codigo = fila["diagnostico"].strip().upper()
        origen_dx = fila["origen"]

        if not identificador or not codigo:

            raise ValueError(
                f"Identificador o diagnostico vacio: {total}"
            )

        if origen_dx not in ["principal", "secundario"]:

            raise ValueError(
                f"Origen diagnostico desconocido: {origen_dx}"
            )

        llave = (identificador, codigo)

        ids_egresos.add(identificador)

        # Crear registro diagnostico unico

        if llave not in diagnosticos:

            diagnosticos[llave] = {
                "id_insp": identificador,
                "id": fila["id"],
                "anio_base": fila["anio_base"],
                "diagnostico": codigo,
                "posicion_f20": fila["posicion_f20"],
                "n_principal": 0,
                "n_secundario": 0,
                "n_registros": 0
            }

        registro = diagnosticos[llave]

        # Verificar concordancia entre registros

        for variable in ["anio_base", "posicion_f20"]:

            if fila[variable] != registro[variable]:

                raise ValueError(
                    f"Discordancia en {variable}: {llave}"
                )

        # Registrar procedencia diagnostica

        if origen_dx == "principal":

            registro["n_principal"] += 1

        else:

            registro["n_secundario"] += 1

        registro["n_registros"] += 1

# 4. Exportacion de diagnosticos unicos

columnas = [
    "id_insp",
    "id",
    "anio_base",
    "diagnostico",
    "posicion_f20",
    "n_principal",
    "n_secundario",
    "n_registros",
    "es_principal",
    "es_secundario"
]

grupos_repetidos = 0
grupos_en_ambas_posiciones = 0
repeticiones_secundarias = 0

ids_f20 = set()

frecuencias = Counter()

with temporal.open(
    "w", encoding="utf-8", newline=""
) as f:

    escritor = csv.DictWriter(
        f, fieldnames=columnas
    )

    escritor.writeheader()

    for registro in diagnosticos.values():

        registro["es_principal"] = int(
            registro["n_principal"] > 0
        )

        registro["es_secundario"] = int(
            registro["n_secundario"] > 0
        )

        if registro["n_registros"] > 1:

            grupos_repetidos += 1

        if (
            registro["es_principal"]
            and registro["es_secundario"]
        ):

            grupos_en_ambas_posiciones += 1

        repeticiones_secundarias += max(
            registro["n_secundario"] - 1, 0
        )

        if registro["diagnostico"].startswith("F20"):

            ids_f20.add(registro["id_insp"])

        frecuencias[registro["diagnostico"]] += 1

        escritor.writerow(registro)

# 5. Auditoria de consolidacion

unicos = len(diagnosticos)
eliminados = total - unicos

print("=" * 60)
print("CONSOLIDACION DE DIAGNOSTICOS UNICOS")
print("=" * 60)

print(f"Registros longitudinales originales: {total:,}")

print(f"Diagnosticos unicos por egreso: {unicos:,}")

print(f"Registros redundantes eliminados: {eliminados:,}")

print(f"Grupos diagnosticos repetidos: {grupos_repetidos:,}")

print(
    "Codigos presentes en ambas posiciones:",
    grupos_en_ambas_posiciones
)

print(
    "Repeticiones entre diagnosticos secundarios:",
    repeticiones_secundarias
)

print(f"Egresos unicos: {len(ids_egresos):,}")

print(f"Egresos con F20: {len(ids_f20):,}")

print(f"Codigos CIE-10 distintos: {len(frecuencias):,}")

# 6. Diagnosticos mas frecuentes

print("\n20 DIAGNOSTICOS MAS FRECUENTES")
print("=" * 60)

for codigo, frecuencia in frecuencias.most_common(20):

    print(codigo, frecuencia)

# 7. Verificacion de integridad

if ids_f20 != ids_egresos:

    raise ValueError(
        "Existen egresos sin F20 despues de la consolidacion"
    )

temporal.replace(salida)

# 8. Finalizacion

print("\nCONSOLIDACION FINALIZADA")
print("=" * 60)

print(f"Tiempo: {time.time() - inicio:.2f} segundos")
print("Archivo generado:", salida)
