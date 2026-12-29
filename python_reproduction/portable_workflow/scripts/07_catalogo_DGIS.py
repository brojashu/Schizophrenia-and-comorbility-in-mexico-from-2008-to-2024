from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
import csv
import time
from pathlib import Path
from collections import Counter
import openpyxl

# ============================================================
# 07. VINCULACION DEL CATALOGO CIE-10 DGIS 2024
# ============================================================

# 1. Rutas

root = F20_ROOT
destino = F20_OUTPUT

archivo_dgis = (
    root / "construcción del diccionario"
    / "DIAGNOSTICOS_20240416.xlsx"
)

archivo_observado = (
    destino / "F20_catalogo_codigos_python.csv"
)

salida_dgis = destino / "CIE10_DGIS_2024_python.csv"
salida_vinculada = destino / "F20_catalogo_DGIS2024_python.csv"
salida_no_encontrados = destino / "F20_codigos_no_DGIS2024.csv"

for archivo in [archivo_dgis, archivo_observado]:

    if not archivo.is_file():
        raise FileNotFoundError(archivo)

inicio = time.time()

# 2. Lectura del catalogo DGIS

libro = openpyxl.load_workbook(
    archivo_dgis,
    read_only=True,
    data_only=True
)

hoja = libro["CIE-ABRIL-2024"]

filas = hoja.iter_rows(values_only=True)

encabezado = next(filas)

columnas = {
    str(nombre).strip().lower(): i
    for i, nombre in enumerate(encabezado)
    if nombre is not None
    and str(nombre).strip()
}

catalogo = {}
duplicados = Counter()
claves_vacias = 0
total_dgis = 0

for fila in filas:

    if all(valor is None for valor in fila):
        continue

    total_dgis += 1

    registro = {
        nombre: fila[indice]
        for nombre, indice in columnas.items()
    }

    clave = registro["catalog_key"]

    if clave is None or not str(clave).strip():

        claves_vacias += 1
        continue

    clave = str(clave).strip().upper()

    if clave in catalogo:

        duplicados[clave] += 1
        continue

    registro["catalog_key"] = clave

    catalogo[clave] = registro

libro.close()

# 3. Auditoria del catalogo original

print("=" * 60)
print("CATALOGO OFICIAL CIE-10 DGIS 2024")
print("=" * 60)

print(f"Registros originales: {total_dgis:,}")
print(f"Claves diagnosticas unicas: {len(catalogo):,}")
print(f"Claves vacias: {claves_vacias:,}")
print(f"Claves duplicadas: {len(duplicados):,}")

if duplicados or claves_vacias:

    raise ValueError(
        "El catalogo contiene claves vacias o duplicadas"
    )

# 4. Exportacion del catalogo DGIS completo

with salida_dgis.open(
    "w", encoding="utf-8", newline=""
) as f:

    escritor = csv.DictWriter(
        f, fieldnames=list(columnas)
    )

    escritor.writeheader()

    for registro in catalogo.values():

        escritor.writerow(registro)

# 5. Lectura de codigos observados

with archivo_observado.open(
    "r", encoding="utf-8-sig", newline=""
) as f:

    lector = csv.DictReader(f)
    campos_originales = lector.fieldnames
    observados = list(lector)

# Metadatos diagnosticos para la vinculacion

variables_dgis = [
    "nombre",
    "clave_capitulo",
    "capitulo",
    "rubrica_type",
    "valid",
    "linf",
    "lsup",
    "lsex",
    "af_prin",
    "year_modifi",
    "year_aplicacion"
]

for variable in variables_dgis:

    if variable not in columnas:

        raise ValueError(
            f"Variable no encontrada en DGIS: {variable}"
        )

campos_salida = campos_originales + [
    "en_catalogo_dgis"
] + variables_dgis

# 6. Vinculacion de codigos

encontrados = 0
no_encontrados = 0

frecuencia_encontrados = 0
frecuencia_no_encontrados = 0

ausentes = []

capitulos_codigos = Counter()
capitulos_diagnosticos = Counter()

with salida_vinculada.open(
    "w", encoding="utf-8", newline=""
) as f:

    escritor = csv.DictWriter(
        f,
        fieldnames=campos_salida
    )

    escritor.writeheader()

    for fila in observados:

        codigo = fila["codigo"].strip().upper()
        frecuencia = int(fila["frecuencia_total"])

        if codigo in catalogo:

            registro = catalogo[codigo]

            fila["en_catalogo_dgis"] = 1

            for variable in variables_dgis:

                fila[variable] = registro[variable]

            encontrados += 1
            frecuencia_encontrados += frecuencia

            capitulo = registro["capitulo"]

            capitulos_codigos[capitulo] += 1
            capitulos_diagnosticos[capitulo] += frecuencia

        else:

            fila["en_catalogo_dgis"] = 0

            for variable in variables_dgis:

                fila[variable] = ""

            no_encontrados += 1
            frecuencia_no_encontrados += frecuencia

            ausentes.append((codigo, frecuencia))

        escritor.writerow(fila)

# 7. Exportacion de codigos no encontrados

with salida_no_encontrados.open(
    "w", encoding="utf-8", newline=""
) as f:

    escritor = csv.writer(f)

    escritor.writerow([
        "codigo",
        "frecuencia_total"
    ])

    for codigo, frecuencia in sorted(
        ausentes,
        key=lambda x: x[1],
        reverse=True
    ):

        escritor.writerow([codigo, frecuencia])

# 8. Auditoria de vinculacion

total_codigos = encontrados + no_encontrados

total_diagnosticos = (
    frecuencia_encontrados
    + frecuencia_no_encontrados
)

print("\nAUDITORIA DE VINCULACION")
print("=" * 60)

print(f"Codigos observados: {total_codigos:,}")
print(f"Codigos encontrados: {encontrados:,}")
print(f"Codigos no encontrados: {no_encontrados:,}")

print(
    f"Cobertura de codigos: "
    f"{100 * encontrados / total_codigos:.4f}%"
)

print(f"Registros diagnosticos: {total_diagnosticos:,}")

print(
    f"Registros vinculados: "
    f"{frecuencia_encontrados:,}"
)

print(
    f"Registros no vinculados: "
    f"{frecuencia_no_encontrados:,}"
)

print(
    f"Cobertura de registros: "
    f"{100 * frecuencia_encontrados / total_diagnosticos:.4f}%"
)

# 9. Codigos no encontrados

print("\nCODIGOS NO ENCONTRADOS")
print("=" * 60)

for codigo, frecuencia in sorted(
    ausentes,
    key=lambda x: x[1],
    reverse=True
):

    print(codigo, frecuencia)

# 10. Distribucion por capitulo

print("\nDISTRIBUCION POR CAPITULO CIE-10")
print("=" * 60)

for capitulo, frecuencia in (
    capitulos_diagnosticos.most_common()
):

    print(
        capitulo,
        "| Codigos:", capitulos_codigos[capitulo],
        "| Registros:", frecuencia
    )

# 11. Finalizacion

print("\nVINCULACION FINALIZADA")
print("=" * 60)

print(f"Tiempo: {time.time() - inicio:.2f} segundos")

print("Catalogo DGIS:", salida_dgis)
print("Catalogo vinculado:", salida_vinculada)
print("Codigos no encontrados:", salida_no_encontrados)
