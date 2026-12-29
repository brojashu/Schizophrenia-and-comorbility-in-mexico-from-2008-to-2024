from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
from pathlib import Path
import pandas as pd
import time

# ============================================================
# 11. CONSTRUCCION DE LA POBLACION ANALITICA
# SAEH Mexico, 2008-2024
# ============================================================

inicio = time.time()

# 1. Rutas

root = F20_ROOT
destino = F20_OUTPUT

carpeta = (
    root / "elegibilidad y auditoría de la población analítica"
)

referencia_stata = (
    carpeta / "F20_auditoria_covariables_v1.dta"
)

salida = destino / "F20_seleccion_analitica_python.csv"

# 2. Recuperacion de bases reproducidas

egresos = pd.read_csv(
    destino / "F20_Egresos_python.csv",
    dtype=str,
    keep_default_na=False
)

mm = pd.read_csv(
    destino / "F20_multimorbilidad_python.csv",
    dtype={"id_insp": "string"}
)

cooper = pd.read_csv(
    destino / "Cooper_sensibilidad_v1_python.csv",
    dtype={"id_insp": "string"}
)

diagnosticos = pd.read_csv(
    destino / "F20_diagnosticos_unicos_python.csv",
    usecols=["id_insp", "diagnostico"],
    dtype=str,
    keep_default_na=False
)

# 3. Integracion de las bases

base = egresos.merge(
    mm.drop(
        columns=["anio_base", "posicion_f20"]
    ),
    on="id_insp",
    validate="one_to_one"
)

base = base.merge(
    cooper.drop(
        columns=["mm_obesidad", "mm_dislipidemia"]
    ),
    on="id_insp",
    validate="one_to_one"
)

if not (
    len(base)
    == len(egresos)
    == len(mm)
    == len(cooper)
):

    raise ValueError(
        "Perdida de observaciones durante la integracion"
    )

base["posicion_f20"] = (
    pd.to_numeric(base["posicion_f20"])
    .astype("int8")
)

# 4. Conversion de edad a años

base["edad_anios"] = pd.to_numeric(
    base["edad"],
    errors="coerce"
).where(
    base["cveedad"].eq("3")
)

# 5. Motivo de egreso

base["motegre_n"] = pd.to_numeric(
    base["motegre"],
    errors="coerce"
)

# 6. Mortalidad intrahospitalaria

base["defuncion_audit"] = (
    base["motegre_n"].map({
        1: 0,
        2: 0,
        3: 0,
        4: 0,
        5: 1,
        6: 0,
        7: 0
    })
)

# 7. Jerarquia de criterios de exclusion

base["seleccion"] = 0

# Edad desconocida

base.loc[
    base["edad_anios"].isna(),
    "seleccion"
] = 1

# Menores de 18 años

base.loc[
    base["seleccion"].eq(0)
    & base["edad_anios"].lt(18),
    "seleccion"
] = 2

# Edad igual o superior a 100 años

base.loc[
    base["seleccion"].eq(0)
    & base["edad_anios"].ge(100),
    "seleccion"
] = 3

# Desenlace desconocido

base.loc[
    base["seleccion"].eq(0)
    & base["defuncion_audit"].isna(),
    "seleccion"
] = 4

# Indicador de elegibilidad

base["elegible"] = (
    base["seleccion"].eq(0)
).astype("int8")

# 8. Covariables demograficas y temporales

base["sexo_n"] = pd.to_numeric(
    base["sexo"],
    errors="coerce"
)

base["anio"] = pd.to_numeric(
    base["anio_base"],
    errors="coerce"
)

base["desc_sexo"] = (
    ~base["sexo_n"].isin([1, 2])
).astype("int8")

# 9. Reclasificacion entre definiciones de multimorbilidad

base["reclasificacion"] = (
    2 * base["multimorb_fisica"]
    + base["mm_cooper"]
).astype("int8")

# 10. Calidad diagnostica
# 0 = Solo F20
# 1 = F20 y R69X
# 2 = Otros diagnosticos registrados

ids_r69 = set(
    diagnosticos.loc[
        diagnosticos["diagnostico"].eq("R69X"),
        "id_insp"
    ]
)

otros_diagnosticos = (
    ~diagnosticos["diagnostico"].str.startswith("F20")
    &
    diagnosticos["diagnostico"].ne("R69X")
)

ids_otros = set(
    diagnosticos.loc[
        otros_diagnosticos,
        "id_insp"
    ]
)

base["calidad_dx"] = 0

base.loc[
    base["id_insp"].isin(ids_r69),
    "calidad_dx"
] = 1

base.loc[
    base["id_insp"].isin(ids_otros),
    "calidad_dx"
] = 2

base["calidad_dx"] = (
    base["calidad_dx"].astype("int8")
)

# 11. Duracion de estancia hospitalaria

base["estancia_dias"] = pd.to_numeric(
    base["dias_esta"],
    errors="coerce"
)

base["categoria_estancia"] = pd.cut(
    base["estancia_dias"],
    bins=[
        -1,
        0,
        1,
        7,
        30,
        90,
        float("inf")
    ],
    labels=[0, 1, 2, 3, 4, 5]
)

if base["categoria_estancia"].isna().any():

    raise ValueError(
        "Existen estancias sin clasificacion"
    )

base["categoria_estancia"] = (
    base["categoria_estancia"].astype("int8")
)

# 12. Validacion cruzada con Stata

referencia = pd.read_stata(
    referencia_stata,
    convert_categoricals=False,
    convert_dates=False
)

referencia["id_insp"] = (
    referencia["id_insp"]
    .astype("string")
    .str.strip()
)

variables = [
    "edad_anios",
    "motegre_n",
    "defuncion_audit",
    "seleccion",
    "elegible",
    "posicion_f20",
    "reclasificacion",
    "sexo_n",
    "desc_sexo",
    "anio",
    "calidad_dx",
    "estancia_dias",
    "categoria_estancia"
]

comparacion = base[
    ["id_insp"] + variables
].merge(
    referencia[
        ["id_insp"] + variables
    ],
    on="id_insp",
    how="inner",
    suffixes=("_python", "_stata"),
    validate="one_to_one"
)

print("=" * 60)
print("VALIDACION CRUZADA PYTHON-STATA")
print("=" * 60)

print(f"Egresos Python: {len(base):,}")
print(f"Egresos Stata: {len(referencia):,}")
print(f"Egresos comparables: {len(comparacion):,}")

total_discordancias = 0

for variable in variables:

    python = comparacion[variable + "_python"]
    stata = comparacion[variable + "_stata"]

    concordancia = (
        python.eq(stata).fillna(False)
        |
        (python.isna() & stata.isna())
    )

    discordancias = int(
        (~concordancia).sum()
    )

    total_discordancias += discordancias

    print(
        variable,
        "| Discordancias:",
        discordancias
    )

print(
    "\nTotal de comparaciones:",
    len(comparacion) * len(variables)
)

print(
    "Total de discordancias:",
    total_discordancias
)

# 13. Auditoria de seleccion

print("\nCRITERIOS DE SELECCION")
print("=" * 60)

etiquetas = {
    0: "Elegible",
    1: "Edad desconocida",
    2: "Menor de 18 años",
    3: "Edad de 100 años o mas",
    4: "Desenlace desconocido"
}

for codigo, etiqueta in etiquetas.items():

    n = int(
        base["seleccion"].eq(codigo).sum()
    )

    print(f"{etiqueta}: {n:,}")

# 14. Poblacion elegible

analitica = base.loc[
    base["elegible"].eq(1)
].copy()

print("\nPOBLACION ANALITICA")
print("=" * 60)

print(f"Egresos iniciales: {len(base):,}")

print(
    f"Egresos excluidos: "
    f"{len(base) - len(analitica):,}"
)

print(f"Egresos elegibles: {len(analitica):,}")

print(
    f"Edad media: "
    f"{analitica['edad_anios'].mean():.4f}"
)

print(
    f"Desviacion estandar de edad: "
    f"{analitica['edad_anios'].std():.4f}"
)

# 15. Mortalidad intrahospitalaria

muertes = int(
    analitica["defuncion_audit"].sum()
)

print("\nMORTALIDAD INTRAHOSPITALARIA")
print("=" * 60)

print(f"Defunciones: {muertes:,}")

print(
    f"Mortalidad: "
    f"{100 * muertes / len(analitica):.4f}%"
)

# 16. Multimorbilidad fisica

print("\nMULTIMORBILIDAD FISICA")
print("=" * 60)

print(
    analitica["carga_mm"]
    .value_counts()
    .sort_index()
    .to_string()
)

print(
    f"Prevalencia: "
    f"{100 * analitica['multimorb_fisica'].mean():.4f}%"
)

# 17. Posicion diagnostica

print("\nCARGA FISICA SEGUN POSICION F20")

print(
    pd.crosstab(
        analitica["posicion_f20"],
        analitica["carga_mm"],
        margins=True
    )
)

# 18. Calidad diagnostica y estancia

print("\nCALIDAD DIAGNOSTICA")

print(
    base["calidad_dx"]
    .value_counts()
    .sort_index()
    .to_string()
)

print("\nCATEGORIA DE ESTANCIA")

print(
    base["categoria_estancia"]
    .value_counts()
    .sort_index()
    .to_string()
)

# 19. Verificacion final

if (
    total_discordancias > 0
    or len(comparacion) != len(base)
    or len(comparacion) != len(referencia)
):

    raise ValueError(
        "Discordancias pendientes de resolver"
    )

# 20. Exportacion

base.to_csv(
    salida,
    index=False,
    encoding="utf-8"
)

print("\n" + "=" * 60)
print("SELECCION ANALITICA VALIDADA")
print("=" * 60)

print(f"Tiempo: {time.time() - inicio:.2f} segundos")
print("Archivo generado:", salida)
