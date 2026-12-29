from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
from pathlib import Path
import pandas as pd
import time

# ============================================================
# 10. SENSIBILIDAD DE ADMISSION ADAPTADO
# SAEH Mexico, 2008-2024
# Version 2
# ============================================================

inicio = time.time()

# 1. Rutas

root = F20_ROOT
destino = F20_OUTPUT

archivo_referencia = (
    root / "Cooper_ADMISSION_2024"
    / "Cooper_sensibilidad_v1.dta"
)

salida = destino / "Cooper_sensibilidad_v1_python.csv"

# 2. Lectura de bases

cooper = pd.read_csv(
    destino / "Cooper_egresos_v3_python.csv",
    dtype={"id_insp": "string"}
)

mapeo = pd.read_csv(
    destino / "Cooper_mapeo_v3_python.csv",
    dtype={"codigo": "string"}
)

diagnosticos = pd.read_csv(
    destino / "F20_diagnosticos_unicos_python.csv",
    usecols=["id_insp", "diagnostico"],
    dtype={
        "id_insp": "string",
        "diagnostico": "string"
    }
)

mm = pd.read_csv(
    destino / "F20_multimorbilidad_python.csv",
    usecols=[
        "id_insp",
        "mm_obesidad",
        "mm_dislipidemia"
    ],
    dtype={"id_insp": "string"}
)

base = cooper.merge(
    mm,
    on="id_insp",
    validate="one_to_one"
)

if len(base) != len(cooper) or len(base) != len(mm):

    raise ValueError(
        "Discordancia en la vinculacion de egresos"
    )

# 3. Identificacion del grupo de anemia

grupos_anemia = (
    mapeo.loc[
        mapeo["codigo"].eq("D649"),
        "grupo_adaptado"
    ]
    .unique()
)

if len(grupos_anemia) != 1:

    raise ValueError(
        "No existe un grupo de anemia identificable de forma unica"
    )

grupo_anemia = grupos_anemia[0]

codigos_anemia = set(
    mapeo.loc[
        mapeo["grupo_adaptado"].eq(grupo_anemia),
        "codigo"
    ]
)

print("=" * 60)
print("AUDITORIA DE ANEMIA EN ADMISSION")
print("=" * 60)

print("Grupo de anemia:", grupo_anemia)
print("Codigos de anemia:", len(codigos_anemia))

# 4. Identificacion de egresos con anemia

ids_anemia = set(
    diagnosticos.loc[
        diagnosticos["diagnostico"].isin(codigos_anemia),
        "id_insp"
    ]
)

ids_d649 = set(
    diagnosticos.loc[
        diagnosticos["diagnostico"].eq("D649"),
        "id_insp"
    ]
)

otros_codigos = codigos_anemia - {"D649"}

ids_otra_anemia = set(
    diagnosticos.loc[
        diagnosticos["diagnostico"].isin(otros_codigos),
        "id_insp"
    ]
)

# 5. Indicadores de anemia

base["anemia_cooper"] = (
    base["id_insp"].isin(ids_anemia)
).astype("int8")

base["anemia_d649"] = (
    base["id_insp"].isin(ids_d649)
).astype("int8")

base["anemia_otra"] = (
    base["id_insp"].isin(ids_otra_anemia)
).astype("int8")

base["anemia_solo_d649"] = (
    base["anemia_d649"].eq(1)
    & base["anemia_otra"].eq(0)
).astype("int8")

# 6. Definicion sin anemia inespecifica aislada

base["n_sin_d649"] = (
    base["n_fisicas_cooper"]
    - base["anemia_solo_d649"]
)

base["mm_sin_d649"] = (
    base["n_sin_d649"] >= 2
).astype("int8")

# 7. Definicion ampliada

base["n_cooper_ampliado"] = (
    base["n_fisicas_cooper"]
    + base["mm_obesidad"]
    + base["mm_dislipidemia"]
)

base["mm_ampliado"] = (
    base["n_cooper_ampliado"] >= 2
).astype("int8")

# 8. Definicion restringida corregida
# Conserva obesidad y dislipidemia.
# Excluye anemia inespecifica aislada D649.
# Pendiente de confirmacion mediante validacion cruzada.

base["n_cooper_restringido"] = (
    base["n_cooper_ampliado"]
    - base["anemia_solo_d649"]
)

base["mm_restringido"] = (
    base["n_cooper_restringido"] >= 2
).astype("int8")

# 9. Auditoria de recuentos

variables_conteo = [
    "n_fisicas_cooper",
    "n_sin_d649",
    "n_cooper_ampliado",
    "n_cooper_restringido"
]

for variable in variables_conteo:

    if base[variable].isna().any():

        raise ValueError(
            f"Valores ausentes en {variable}"
        )

    if (base[variable] < 0).any():

        raise ValueError(
            f"Recuentos negativos en {variable}"
        )

# 10. Lectura de referencia Stata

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
    "anemia_cooper",
    "anemia_d649",
    "anemia_otra",
    "anemia_solo_d649",
    "n_sin_d649",
    "mm_sin_d649",
    "n_cooper_ampliado",
    "n_cooper_restringido",
    "mm_ampliado",
    "mm_restringido"
]

# 11. Validacion cruzada Python-Stata

comparacion = base.merge(
    referencia[["id_insp"] + variables],
    on="id_insp",
    how="inner",
    suffixes=("_python", "_stata"),
    validate="one_to_one"
)

print("\nVALIDACION CRUZADA PYTHON-STATA")
print("=" * 60)

print(f"Egresos Python: {len(base):,}")
print(f"Egresos Stata: {len(referencia):,}")
print(f"Egresos comparables: {len(comparacion):,}")

print(
    "Egresos exclusivos Python:",
    len(base) - len(comparacion)
)

print(
    "Egresos exclusivos Stata:",
    len(referencia) - len(comparacion)
)

total_discordancias = 0

for variable in variables:

    concordancia = (
        comparacion[variable + "_python"]
        .eq(comparacion[variable + "_stata"])
        .fillna(False)
    )

    discordancias = int((~concordancia).sum())

    total_discordancias += discordancias

    print(
        variable,
        "| Discordancias:",
        discordancias
    )

print(
    "\nTotal de valores comparados:",
    len(comparacion) * len(variables)
)

print(
    "Total de discordancias:",
    total_discordancias
)

# 12. Resultados de sensibilidad

print("\nRESULTADOS DE SENSIBILIDAD")
print("=" * 60)

for variable in [
    "mm_cooper",
    "mm_sin_d649",
    "mm_ampliado",
    "mm_restringido"
]:

    n = int(base[variable].sum())
    prevalencia = 100 * base[variable].mean()

    print(
        f"{variable}: {n:,} "
        f"({prevalencia:.4f}%)"
    )

# 13. Distribucion del numero de enfermedades

print("\nDISTRIBUCION DEL NUMERO DE ENFERMEDADES")
print("=" * 60)

for variable in variables_conteo:

    print("\nVariable:", variable)

    print(
        base[variable]
        .value_counts()
        .sort_index()
        .to_string()
    )

# 14. Auditoria de anemia

print("\nAUDITORIA DE ANEMIA")
print("=" * 60)

for variable in [
    "anemia_cooper",
    "anemia_d649",
    "anemia_otra",
    "anemia_solo_d649"
]:

    print(
        variable,
        int(base[variable].sum())
    )

# 15. Reclasificacion entre definiciones

print("\nADMISSION ORIGINAL VS AMPLIADO")
print("=" * 60)

print(
    pd.crosstab(
        base["mm_cooper"],
        base["mm_ampliado"],
        margins=True
    )
)

print("\nADMISSION AMPLIADO VS RESTRINGIDO")
print("=" * 60)

print(
    pd.crosstab(
        base["mm_ampliado"],
        base["mm_restringido"],
        margins=True
    )
)

# 16. Verificacion final

if (
    total_discordancias > 0
    or len(comparacion) != len(base)
    or len(comparacion) != len(referencia)
):

    raise ValueError(
        "Las definiciones requieren revision adicional"
    )

# 17. Exportacion

base.to_csv(
    salida,
    index=False,
    encoding="utf-8"
)

print("\n" + "=" * 60)
print("VALIDACION FINALIZADA SIN DISCORDANCIAS")
print("=" * 60)

print(f"Tiempo: {time.time() - inicio:.2f} segundos")
print("Archivo generado:", salida)
