from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
import csv
import time
import re
from pathlib import Path
from collections import Counter, defaultdict

# ============================================================
# 03. EXTRACCION DE EGRESOS HOSPITALARIOS F20
# SAEH Mexico, 2008-2024
# Version 3
# ============================================================

# 1. Rutas

root = F20_ROOT
destino = F20_OUTPUT

destino.mkdir(exist_ok=True)

afecciones = destino / "F20_Afecciones_python.csv"
egresos = root / "base_egresos2008_2024.csv"

salida = destino / "F20_Egresos_python.csv"
temporal = salida.with_suffix(".tmp")

auditoria = destino / "F20_auditoria_codificacion.csv"

for archivo in [afecciones, egresos]:

    if not archivo.is_file():
        raise FileNotFoundError(archivo)

# 2. Gestion de codificacion

patron_bytes = re.compile(r"[\udc80-\udcff]")


def recuperar_byte(coincidencia):

    dato = bytes([ord(coincidencia.group()) - 0xDC00])

    try:
        return dato.decode("cp1252")

    except UnicodeDecodeError:
        return dato.decode("latin-1")


# 3. Identificadores con F20 secundario

ids_secundarios = set()
anios_secundarios = defaultdict(set)

with afecciones.open(
    "r", encoding="utf-8-sig", newline=""
) as f:

    for fila in csv.DictReader(f):

        identificador = fila["id_insp"].strip()

        if identificador:

            ids_secundarios.add(identificador)

            anios_secundarios[identificador].add(
                fila["anio_base"].strip()
            )

print("=" * 60)
print("EXTRACCION DE EGRESOS HOSPITALARIOS F20")
print("=" * 60)

print(
    "Identificadores F20 secundario:",
    len(ids_secundarios)
)

# 4. Contadores

total = 0
seleccionados = 0
sin_id = 0
duplicados = 0
discordancia_anio = 0

registros_reparados = 0
bytes_reparados = 0

dx_irregulares = 0
dx_irregulares_seleccionados = 0

ids_encontrados = set()
ids_seleccionados = set()

posiciones = Counter()
anios = Counter()
anios_posicion = Counter()
codigos_irregulares = Counter()

inicio = time.time()

# 5. Extraccion de egresos

with egresos.open(
    "r",
    encoding="utf-8-sig",
    errors="surrogateescape",
    newline=""
) as f, temporal.open(
    "w",
    encoding="utf-8",
    newline=""
) as g:

    lector = csv.reader(f)
    escritor = csv.writer(g)

    encabezado = next(lector)

    escritor.writerow(encabezado + [
        "f20_principal",
        "f20_secundario",
        "posicion_f20"
    ])

    idx_id = encabezado.index("id_insp")
    idx_anio = encabezado.index("anio_base")
    idx_dx = encabezado.index("afecprin")

    for fila in lector:

        total += 1

        # Verificacion estructural

        if len(fila) != len(encabezado):

            raise ValueError(
                f"Fila irregular: {total}"
            )

        identificador = fila[idx_id].strip()
        anio = fila[idx_anio].strip()
        codigo = fila[idx_dx].strip().upper()

        # Auditoria de identificadores y año

        if (
            patron_bytes.search(identificador)
            or patron_bytes.search(anio)
        ):

            raise ValueError(
                f"Codificacion irregular en ID o año: {total}"
            )

        # Auditoria de diagnosticos irregulares

        dx_irregular = bool(patron_bytes.search(codigo))

        if dx_irregular:

            dx_irregulares += 1

            codigos_irregulares[repr(codigo)] += 1

        # Identificacion de F20

        principal = codigo.startswith("F20")
        secundario = identificador in ids_secundarios

        if principal or secundario:

            if dx_irregular:

                dx_irregulares_seleccionados += 1

            # Posicion diagnostica

            if principal and secundario:
                posicion = 3

            elif principal:
                posicion = 1

            else:
                posicion = 2

            # Auditoria de vinculacion

            if secundario:

                ids_encontrados.add(identificador)

                if anio not in anios_secundarios[identificador]:

                    discordancia_anio += 1

            # Auditoria de identificadores

            if not identificador:

                sin_id += 1

            elif identificador in ids_seleccionados:

                duplicados += 1

            else:

                ids_seleccionados.add(identificador)

            # Recuperacion de caracteres incompatibles

            fila_reparada = []
            reparaciones_fila = 0

            for campo in fila:

                campo_reparado, reparaciones = patron_bytes.subn(
                    recuperar_byte,
                    campo
                )

                fila_reparada.append(campo_reparado)

                reparaciones_fila += reparaciones

            if reparaciones_fila > 0:

                registros_reparados += 1
                bytes_reparados += reparaciones_fila

            # Exportacion

            escritor.writerow(fila_reparada + [
                int(principal),
                int(secundario),
                posicion
            ])

            seleccionados += 1

            posiciones[posicion] += 1
            anios[anio] += 1
            anios_posicion[(anio, posicion)] += 1

        # Seguimiento

        if total % 5_000_000 == 0:

            print(
                f"Registros procesados: {total:,}",
                flush=True
            )

# 6. Consolidacion de archivo

temporal.replace(salida)

# 7. Exportacion de auditoria de codificacion

with auditoria.open(
    "w", encoding="utf-8", newline=""
) as f:

    escritor = csv.writer(f)

    escritor.writerow([
        "codigo_original_representado",
        "frecuencia"
    ])

    for codigo, frecuencia in codigos_irregulares.most_common():

        escritor.writerow([codigo, frecuencia])

# 8. Resultados

print("\nRESULTADOS DE LA EXTRACCION")
print("=" * 60)

print(f"Egresos originales: {total:,}")
print(f"Egresos seleccionados: {seleccionados:,}")
print(f"Identificadores unicos: {len(ids_seleccionados):,}")
print(f"Registros adicionales por ID repetido: {duplicados:,}")
print(f"Registros sin ID: {sin_id:,}")
print(f"Discordancias de año: {discordancia_anio:,}")

# 9. Auditoria de codificacion

print("\nAUDITORIA DE CODIFICACION")
print("=" * 60)

print(f"Diagnosticos con bytes incompatibles: {dx_irregulares:,}")

print(
    "Diagnosticos con bytes incompatibles seleccionados:",
    dx_irregulares_seleccionados
)

print(f"Registros seleccionados reparados: {registros_reparados:,}")
print(f"Bytes recuperados: {bytes_reparados:,}")
print(f"Codigos irregulares distintos: {len(codigos_irregulares):,}")

print("\nCODIGOS IRREGULARES MAS FRECUENTES")

for codigo, frecuencia in codigos_irregulares.most_common(20):

    print(codigo, frecuencia)

# 10. Auditoria de vinculacion

print("\nVINCULACION DE DIAGNOSTICOS SECUNDARIOS")
print("=" * 60)

print(
    "Identificadores encontrados:",
    len(ids_encontrados)
)

print(
    "Identificadores no encontrados:",
    len(ids_secundarios - ids_encontrados)
)

# 11. Posicion diagnostica

print("\nPOSICION DIAGNOSTICA")
print("=" * 60)

print("Solo principal:", posiciones[1])
print("Solo secundaria:", posiciones[2])
print("Ambas:", posiciones[3])

# 12. Distribucion temporal

print("\nDISTRIBUCION ANUAL")
print("=" * 60)

print("Año\tPrincipal\tSecundaria\tAmbas\tTotal")

for anio in sorted(anios):

    print(
        anio,
        anios_posicion[(anio, 1)],
        anios_posicion[(anio, 2)],
        anios_posicion[(anio, 3)],
        anios[anio],
        sep="\t"
    )

# 13. Finalizacion

print("\n" + "=" * 60)
print("EXTRACCION FINALIZADA")
print("=" * 60)

print(f"Tiempo: {time.time() - inicio:.2f} segundos")

print(
    f"Tamaño del archivo (MB): "
    f"{salida.stat().st_size / 1024**2:.2f}"
)

print("Archivo generado:", salida)
print("Auditoria generada:", auditoria)
