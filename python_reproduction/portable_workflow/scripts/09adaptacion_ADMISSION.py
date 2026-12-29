from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
import time
from pathlib import Path
from collections import Counter
import pandas as pd

# ============================================================
# 09. REPRODUCCION DE ADMISSION ADAPTADO
# SAEH Mexico, 2008-2024
# ============================================================

# 1. Rutas

root = F20_ROOT
carpeta = root / "Cooper_ADMISSION_2024"
destino = F20_OUTPUT

archivo_excel = carpeta / "Cooper_2024.xlsx"

archivo_original = carpeta / "Cooper_original.dta"

archivo_adaptado = carpeta / "Cooper_adaptado_v3.dta"

archivo_mapeo = carpeta / "Cooper_mapeo_v3.dta"

archivo_referencia = carpeta / "Cooper_egresos_v3.dta"

archivo_diagnosticos = (
    destino / "F20_diagnosticos_unicos_python.csv"
)

archivo_mm = destino / "F20_multimorbilidad_python.csv"

salida_mapeo = destino / "Cooper_mapeo_v3_python.csv"

salida_egresos = destino / "Cooper_egresos_v3_python.csv"

inicio = time.time()

# 2. Lectura de la clasificacion original ADMISSION

original_excel = pd.read_excel(
    archivo_excel,
    sheet_name="Suppl.Table2-ICD10codes_updated",
    usecols=[0, 1, 2],
    dtype=str,
    keep_default_na=False
)

original_excel.columns = [
    "enfermedad",
    "codigo",
    "descripcion"
]

original_stata = pd.read_stata(
    archivo_original,
    convert_categoricals=False
)

original_stata = original_stata[
    ["A", "B", "C"]
].copy()

original_stata.columns = [
    "enfermedad",
    "codigo",
    "descripcion"
]

# Excluir encabezado importado como observacion

original_stata = original_stata.loc[
    ~(
        original_stata["enfermedad"]
        .str.strip()
        .eq("Condition")
        &
        original_stata["codigo"]
        .str.strip()
        .eq("ICD 10 code")
    )
].copy()

# Normalizacion de ambas fuentes

def preparar_original(datos):

    datos = datos.copy()

    for variable in [
        "enfermedad",
        "codigo",
        "descripcion"
    ]:

        datos[variable] = (
            datos[variable]
            .fillna("")
            .astype(str)
            .str.strip()
        )

    datos["codigo"] = datos["codigo"].str.upper()

    datos = datos.loc[
        datos["enfermedad"].ne("")
        & datos["codigo"].ne("")
    ]

    return datos


original_excel = preparar_original(original_excel)
original_stata = preparar_original(original_stata)

pares_excel = Counter(
    original_excel[
        ["enfermedad", "codigo"]
    ].itertuples(index=False, name=None)
)

pares_stata = Counter(
    original_stata[
        ["enfermedad", "codigo"]
    ].itertuples(index=False, name=None)
)

print("=" * 60)
print("AUDITORIA DE LA FUENTE ORIGINAL ADMISSION")
print("=" * 60)

print("Registros Excel:", len(original_excel))
print("Registros Stata:", len(original_stata))

print(
    "Registros exclusivos de Excel:",
    sum((pares_excel - pares_stata).values())
)

print(
    "Registros exclusivos de Stata:",
    sum((pares_stata - pares_excel).values())
)

# 3. Recuperacion de la adaptacion clinica definitiva

adaptado = pd.read_stata(
    archivo_adaptado,
    convert_categoricals=False
)

print("\nADAPTACION MEXICANA DEFINITIVA")
print("=" * 60)

print("Registros de adaptacion:", len(adaptado))

print("\nElegibilidad v3:")

print(
    adaptado["elegible_v3"]
    .value_counts(dropna=False)
    .to_string()
)

# Seleccionar codigos elegibles

elegibles = adaptado.loc[
    adaptado["elegible_v3"].eq(1)
].copy()

print("\nOrigen de codigos elegibles:")

print(
    elegibles["origen_codigo"]
    .value_counts(dropna=False)
    .to_string()
)

# 4. Reconstruccion del mapeo definitivo

mapeo = elegibles[
    ["codigo_mx", "grupo_adaptado"]
].copy()

mapeo = mapeo.rename(
    columns={"codigo_mx": "codigo"}
)

mapeo["codigo"] = (
    mapeo["codigo"]
    .astype("string")
    .str.strip()
    .str.upper()
)

if mapeo.isna().any().any():

    raise ValueError(
        "Mapeo con valores ausentes"
    )

if mapeo["codigo"].eq("").any():

    raise ValueError(
        "Mapeo con codigos vacios"
    )

mapeo = mapeo.drop_duplicates()

# 5. Validacion del mapeo con Stata

mapeo_stata = pd.read_stata(
    archivo_mapeo,
    convert_categoricals=False
)

mapeo_stata["codigo"] = (
    mapeo_stata["codigo"]
    .astype("string")
    .str.strip()
    .str.upper()
)

pares_python = set(
    mapeo.itertuples(index=False, name=None)
)

pares_stata = set(
    mapeo_stata[
        ["codigo", "grupo_adaptado"]
    ].itertuples(index=False, name=None)
)

exclusivos_python = pares_python - pares_stata
exclusivos_stata = pares_stata - pares_python

print("\nVALIDACION DEL MAPEO ADAPTADO")
print("=" * 60)

print("Pares codigo-grupo Python:", len(pares_python))
print("Pares codigo-grupo Stata:", len(pares_stata))

print("Exclusivos Python:", len(exclusivos_python))
print("Exclusivos Stata:", len(exclusivos_stata))

print(
    "Grupos de enfermedad:",
    mapeo["grupo_adaptado"].nunique()
)

if exclusivos_python or exclusivos_stata:

    print("Ejemplos exclusivos Python:")

    print(list(exclusivos_python)[:10])

    print("Ejemplos exclusivos Stata:")

    print(list(exclusivos_stata)[:10])

    raise ValueError(
        "El mapeo reconstruido no coincide con Stata"
    )

mapeo.to_csv(
    salida_mapeo,
    index=False,
    encoding="utf-8"
)

# 6. Aplicacion sobre diagnosticos originales

diagnosticos = pd.read_csv(
    archivo_diagnosticos,
    usecols=["id_insp", "diagnostico"],
    dtype={
        "id_insp": "string",
        "diagnostico": "string"
    }
)

diagnosticos = diagnosticos.rename(
    columns={"diagnostico": "codigo"}
)

diagnosticos["codigo"] = (
    diagnosticos["codigo"]
    .str.strip()
    .str.upper()
)

vinculados = diagnosticos.merge(
    mapeo,
    on="codigo",
    how="inner"
)

print("\nAPLICACION DEL MAPEO")
print("=" * 60)

print(
    "Codigos diagnosticos observados y clasificados:",
    vinculados["codigo"].nunique()
)

print(
    "Correspondencias diagnostico-grupo:",
    len(vinculados)
)

# 7. Consolidacion de grupos por egreso

grupos_unicos = vinculados[
    ["id_insp", "grupo_adaptado"]
].drop_duplicates()

cooper = (
    grupos_unicos
    .groupby("id_insp")["grupo_adaptado"]
    .nunique()
    .reset_index(name="n_fisicas_cooper")
)

# Recuperar todos los egresos, incluidos los que no
# tienen enfermedades en el sistema ADMISSION.

cohorte = pd.read_csv(
    archivo_mm,
    usecols=[
        "id_insp",
        "carga_mm",
        "n_enfermedades_fisicas",
        "multimorb_fisica"
    ],
    dtype={"id_insp": "string"}
)

cooper = cohorte[["id_insp"]].merge(
    cooper,
    on="id_insp",
    how="left",
    validate="one_to_one"
)

cooper["n_fisicas_cooper"] = (
    cooper["n_fisicas_cooper"]
    .fillna(0)
    .astype(int)
)

cooper["mm_cooper"] = (
    cooper["n_fisicas_cooper"] >= 2
).astype("int8")

cooper["carga_cooper"] = (
    cooper["n_fisicas_cooper"]
    .clip(upper=2)
    .astype("int8")
)

# 8. Resultados

print("\nMULTIMORBILIDAD SEGUN ADMISSION")
print("=" * 60)

print("Egresos:", len(cooper))

print("\nNumero de enfermedades:")

print(
    cooper["n_fisicas_cooper"]
    .value_counts()
    .sort_index()
    .to_string()
)

print("\nCarga de enfermedad:")

print(
    cooper["carga_cooper"]
    .value_counts()
    .sort_index()
    .to_string()
)

print(
    f"\nMultimorbilidad: "
    f"{cooper['mm_cooper'].sum():,}"
)

print(
    f"Prevalencia: "
    f"{100 * cooper['mm_cooper'].mean():.4f}%"
)

# 9. Comparacion con diccionario principal

comparacion_definiciones = cohorte.merge(
    cooper,
    on="id_insp",
    validate="one_to_one"
)

print("\nDICCIONARIO PRINCIPAL VS ADMISSION")

print(
    pd.crosstab(
        comparacion_definiciones["carga_mm"],
        comparacion_definiciones["carga_cooper"],
        margins=True
    )
)

# 10. Validacion cruzada con Stata

referencia = pd.read_stata(
    archivo_referencia,
    convert_categoricals=False
)

referencia["id_insp"] = (
    referencia["id_insp"]
    .astype("string")
    .str.strip()
)

variables = [
    "n_fisicas_cooper",
    "mm_cooper",
    "carga_cooper"
]

comparacion = cooper.merge(
    referencia[
        ["id_insp"] + variables
    ],
    on="id_insp",
    how="inner",
    suffixes=("_python", "_stata"),
    validate="one_to_one"
)

print("\nVALIDACION CRUZADA PYTHON-STATA")
print("=" * 60)

print("Egresos Python:", len(cooper))
print("Egresos Stata:", len(referencia))
print("Egresos comparables:", len(comparacion))

print(
    "Exclusivos Python:",
    len(cooper) - len(comparacion)
)

print(
    "Exclusivos Stata:",
    len(referencia) - len(comparacion)
)

for variable in variables:

    concordancia = (
        comparacion[variable + "_python"]
        .eq(comparacion[variable + "_stata"])
        .fillna(False)
    )

    discordancias = (~concordancia).sum()

    print(
        variable,
        "| Discordancias:",
        discordancias
    )

# 11. Exportacion

cooper.to_csv(
    salida_egresos,
    index=False,
    encoding="utf-8"
)

print("\nPROCESAMIENTO FINALIZADO")
print("=" * 60)

print(f"Tiempo: {time.time() - inicio:.2f} segundos")

print("Mapeo generado:", salida_mapeo)
print("Egresos generados:", salida_egresos)
