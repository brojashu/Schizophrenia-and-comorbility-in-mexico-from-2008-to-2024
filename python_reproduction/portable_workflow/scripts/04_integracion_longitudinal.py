from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
import csv
import time
from pathlib import Path
from collections import Counter

# ============================================================
# 04. INTEGRACION LONGITUDINAL DE DIAGNOSTICOS
# SAEH Mexico, 2008-2024
# ============================================================

# 1. Rutas

root = F20_ROOT
destino = F20_OUTPUT

egresos = destino / "F20_Egresos_python.csv"

afecciones = (
    root / "Base_Saeh_afecciones_2008_2024"
    / "afecciones_2008_2024.csv"
)

salida = destino / "F20_integrada_long_python.csv"
temporal = salida.with_suffix(".tmp")

for archivo in [egresos, afecciones]:

    if not archivo.is_file():
        raise FileNotFoundError(archivo)

inicio = time.time()

# 2. Recuperar poblacion de egresos

cohorte = {}

with egresos.open(
    "r", encoding="utf-8-sig", newline=""
) as f:

    for fila in csv.DictReader(f):

        identificador = fila["id_insp"].strip()

        if not identificador:
            raise ValueError("Identificador vacio")

        if identificador in cohorte:
            raise ValueError("Identificador duplicado")

        cohorte[identificador] = fila

print("Egresos en la cohorte:", len(cohorte))

# 3. Contadores

total_afecciones = 0
diagnosticos_principales = 0
diagnosticos_secundarios = 0

f20_principales = 0
f20_secundarios = 0

discordancias_anio = 0
discordancias_id = 0

diagnosticos_vacios = 0

ids_con_secundarios = set()
ids_f20_secundario = set()

distribucion = Counter()

# 4. Construccion de base longitudinal

with temporal.open(
    "w", encoding="utf-8", newline=""
) as g:

    escritor = csv.writer(g)

    escritor.writerow([
        "id_insp",
        "id",
        "anio_base",
        "diagnostico_original",
        "diagnostico",
        "origen",
        "numafec",
        "posicion_f20"
    ])

    # 4.1 Diagnosticos principales

    for identificador, fila in cohorte.items():

        codigo_original = fila["afecprin"]
        codigo = codigo_original.strip().upper()

        if not codigo:
            diagnosticos_vacios += 1

        escritor.writerow([
            identificador,
            fila["id"],
            fila["anio_base"],
            codigo_original,
            codigo,
            "principal",
            "",
            fila["posicion_f20"]
        ])

        diagnosticos_principales += 1

        if codigo.startswith("F20"):
            f20_principales += 1

        distribucion[fila["anio_base"]] += 1

    print(
        "Diagnosticos principales incorporados:",
        diagnosticos_principales
    )

    # 4.2 Diagnosticos secundarios

    with afecciones.open(
        "r", encoding="utf-8-sig", newline=""
    ) as f:

        lector = csv.reader(f)
        encabezado = next(lector)

        idx_id = encabezado.index("id_insp")
        idx_id_original = encabezado.index("id")
        idx_anio = encabezado.index("anio_base")
        idx_dx = encabezado.index("afec")
        idx_num = encabezado.index("numafec")

        for fila in lector:

            total_afecciones += 1

            if len(fila) != len(encabezado):

                raise ValueError(
                    f"Fila irregular: {total_afecciones}"
                )

            identificador = fila[idx_id].strip()

            if identificador in cohorte:

                egreso = cohorte[identificador]

                anio = fila[idx_anio].strip()

                if anio != egreso["anio_base"].strip():

                    discordancias_anio += 1

                if (
                    fila[idx_id_original].strip()
                    != egreso["id"].strip()
                ):

                    discordancias_id += 1

                codigo_original = fila[idx_dx]
                codigo = codigo_original.strip().upper()

                if not codigo:

                    diagnosticos_vacios += 1

                escritor.writerow([
                    identificador,
                    fila[idx_id_original],
                    anio,
                    codigo_original,
                    codigo,
                    "secundario",
                    fila[idx_num],
                    egreso["posicion_f20"]
                ])

                diagnosticos_secundarios += 1

                ids_con_secundarios.add(identificador)

                distribucion[anio] += 1

                if codigo.startswith("F20"):

                    f20_secundarios += 1
                    ids_f20_secundario.add(identificador)

            if total_afecciones % 5_000_000 == 0:

                print(
                    f"Afecciones procesadas: {total_afecciones:,}",
                    flush=True
                )

# 5. Auditoria de integridad

print("\nRESULTADOS DE LA INTEGRACION")
print("=" * 60)

print(f"Egresos unicos: {len(cohorte):,}")

print(f"Afecciones originales: {total_afecciones:,}")

print(f"Diagnosticos principales: {diagnosticos_principales:,}")

print(f"Diagnosticos secundarios: {diagnosticos_secundarios:,}")

print(
    "Total de registros longitudinales:",
    diagnosticos_principales + diagnosticos_secundarios
)

print(f"Diagnosticos vacios: {diagnosticos_vacios:,}")

print("\nAUDITORIA DE F20")
print("=" * 60)

print(f"F20 principales: {f20_principales:,}")
print(f"F20 secundarios: {f20_secundarios:,}")

print(
    "Egresos unicos con F20 secundario:",
    len(ids_f20_secundario)
)

print("\nAUDITORIA DE VINCULACION")
print("=" * 60)

print(
    "Egresos con diagnosticos secundarios:",
    len(ids_con_secundarios)
)

print(
    "Egresos sin diagnosticos secundarios:",
    len(cohorte) - len(ids_con_secundarios)
)

print(f"Discordancias de año: {discordancias_anio:,}")
print(f"Discordancias de ID original: {discordancias_id:,}")

# 6. Distribucion anual

print("\nREGISTROS LONGITUDINALES POR AÑO")

for anio, frecuencia in sorted(distribucion.items()):

    print(anio, frecuencia)

# 7. Verificacion y consolidacion

if discordancias_anio > 0 or discordancias_id > 0:

    raise ValueError(
        "Existen discordancias de vinculacion. "
        "Revisar antes de consolidar la base."
    )

temporal.replace(salida)

print("\nINTEGRACION FINALIZADA")
print("=" * 60)

print(f"Tiempo: {time.time() - inicio:.2f} segundos")
print("Archivo generado:", salida)
