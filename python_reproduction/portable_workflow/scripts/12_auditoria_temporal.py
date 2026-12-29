from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
from pathlib import Path
import pandas as pd
import numpy as np
import time

# ============================================================
# 12. AUDITORIA TEMPORAL E INSTITUCIONAL
# SAEH Mexico, 2008-2024
# ============================================================

inicio = time.time()

# 1. Rutas

root = F20_ROOT

destino = F20_OUTPUT

carpeta = (
    root / "elegibilidad y auditoría de la población analítica"
)

archivo_referencia = (
    carpeta / "F20_auditoria_covariables_v1.dta"
)

salida = (
    destino / "F20_auditoria_covariables_python.csv"
)

# 2. Recuperacion de la poblacion analitica

base = pd.read_csv(
    destino / "F20_seleccion_analitica_python.csv",
    dtype={
        "id_insp": "string",
        "clues": "string",
        "ingre": "string",
        "egreso": "string"
    }
)

# 3. Conversion de fechas
# SAEH utiliza formato mes/dia/año

fecha_ingreso = pd.to_datetime(
    base["ingre"].str.strip(),
    format="%m/%d/%Y",
    errors="coerce"
)

fecha_egreso = pd.to_datetime(
    base["egreso"].str.strip(),
    format="%m/%d/%Y",
    errors="coerce"
)

# Conversion al sistema de fechas de Stata:
# dias transcurridos desde 01/01/1960

origen_stata = pd.Timestamp("1960-01-01")

base["fecha_ingreso"] = (
    fecha_ingreso - origen_stata
).dt.days

base["fecha_egreso"] = (
    fecha_egreso - origen_stata
).dt.days

# 4. Duracion hospitalaria calculada

base["estancia_calculada"] = (
    fecha_egreso - fecha_ingreso
).dt.days

base["diferencia_estancia"] = (
    base["estancia_dias"]
    - base["estancia_calculada"]
)

# 5. Estancia expresada en años

base["estancia_anios"] = (
    base["estancia_calculada"] / 365.25
)

# 6. Edad estimada al egreso

base["edad_egreso_estimada"] = (
    base["edad_anios"]
    + base["estancia_anios"]
)

# 7. Año de ingreso y egreso

base["anio_ingreso"] = (
    fecha_ingreso.dt.year
)

base["anio_egreso"] = (
    fecha_egreso.dt.year
)

# 8. Estancia hospitalaria prolongada

base["estancia_prolongada"] = (
    base["estancia_dias"] > 365
).astype("int8")

# 9. Indicadores de control de calidad

# Fechas ausentes o incompatibles

base["qc_fechas"] = (
    fecha_ingreso.isna()
    | fecha_egreso.isna()
).astype("int8")

# Cronologia incompatible

base["qc_cronologia"] = (
    base["estancia_calculada"] < 0
).astype("int8")

# Diferencia superior a un dia

base["qc_duracion"] = (
    base["diferencia_estancia"].abs() > 1
).astype("int8")

# Edad estimada superior a 120 años

base["qc_edad"] = np.where(
    base["edad_egreso_estimada"].isna(),
    np.nan,
    (
        base["edad_egreso_estimada"] > 120
    ).astype("int8")
)

# Discordancia del año

base["qc_anio"] = (
    base["anio_egreso"].ne(base["anio"])
).astype("int8")

# Control compuesto de calidad temporal
# qc_anio se conserva como indicador independiente

base["qc_temporal"] = (
    base["qc_fechas"].eq(1)
    | base["qc_cronologia"].eq(1)
    | base["qc_duracion"].eq(1)
    | base["qc_edad"].eq(1)
).astype("int8")

# 10. Soporte institucional

base["n_egresos_clues"] = (
    base.groupby(
        "clues",
        dropna=False
    )["elegible"]
    .transform("sum")
)

# 11. Validacion cruzada con Stata

variables = [
    "fecha_ingreso",
    "fecha_egreso",
    "estancia_calculada",
    "diferencia_estancia",
    "estancia_anios",
    "edad_egreso_estimada",
    "anio_ingreso",
    "anio_egreso",
    "estancia_prolongada",
    "qc_fechas",
    "qc_cronologia",
    "qc_duracion",
    "qc_edad",
    "qc_anio",
    "qc_temporal",
    "n_egresos_clues"
]

referencia = pd.read_stata(
    archivo_referencia,
    columns=["id_insp"] + variables,
    convert_categoricals=False,
    convert_dates=False
)

referencia["id_insp"] = (
    referencia["id_insp"]
    .astype("string")
    .str.strip()
)

comparacion = base[
    ["id_insp"] + variables
].merge(
    referencia,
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

# Variables que requieren tolerancia numerica

variables_continuas = [
    "estancia_anios",
    "edad_egreso_estimada"
]

for variable in variables:

    python = comparacion[variable + "_python"]
    stata = comparacion[variable + "_stata"]

    if variable in variables_continuas:

        concordancia = np.isclose(
            python.to_numpy(dtype=float),
            stata.to_numpy(dtype=float),
            rtol=0,
            atol=1e-9,
            equal_nan=True
        )

        discordancias = int(
            (~concordancia).sum()
        )

    else:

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

# 12. Auditoria de calidad temporal

print("\nCONTROL DE CALIDAD TEMPORAL")
print("=" * 60)

variables_qc = [
    "estancia_prolongada",
    "qc_fechas",
    "qc_cronologia",
    "qc_duracion",
    "qc_edad",
    "qc_anio",
    "qc_temporal"
]

for variable in variables_qc:

    print(
        variable,
        "| Positivos:",
        int(base[variable].eq(1).sum()),
        "| Ausentes:",
        int(base[variable].isna().sum())
    )

# 13. Soporte institucional

print("\nSOPORTE INSTITUCIONAL")
print("=" * 60)

print(
    "Establecimientos iniciales:",
    base["clues"].nunique()
)

analitica = base.loc[
    base["elegible"].eq(1)
].copy()

print(
    "Establecimientos elegibles:",
    analitica["clues"].nunique()
)

print(
    "Maximo de egresos por establecimiento:",
    int(base["n_egresos_clues"].max())
)

# 14. Distribucion temporal de la poblacion elegible

print("\nSOPORTE ANUAL")
print("=" * 60)

soporte_anual = (
    analitica.groupby("anio")
    .agg(
        egresos=("id_insp", "size"),
        defunciones=("defuncion_audit", "sum"),
        multimorbilidad=("multimorb_fisica", "sum"),
        establecimientos=("clues", "nunique")
    )
)

soporte_anual["mortalidad_pct"] = (
    100 * soporte_anual["defunciones"]
    / soporte_anual["egresos"]
)

soporte_anual["multimorbilidad_pct"] = (
    100 * soporte_anual["multimorbilidad"]
    / soporte_anual["egresos"]
)

print(
    soporte_anual.round(4).to_string()
)

# 15. Calidad temporal en poblacion elegible

print("\nCALIDAD TEMPORAL EN POBLACION ELEGIBLE")

print(
    pd.crosstab(
        analitica["qc_temporal"],
        analitica["defuncion_audit"],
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
        "Discordancias temporales pendientes de revision"
    )

# 17. Exportacion

base.to_csv(
    salida,
    index=False,
    encoding="utf-8"
)

soporte_anual.to_csv(
    destino / "F20_soporte_anual_python.csv",
    encoding="utf-8"
)

print("\n" + "=" * 60)
print("AUDITORIA TEMPORAL VALIDADA")
print("=" * 60)

print(f"Tiempo: {time.time() - inicio:.2f} segundos")
print("Archivo generado:", salida)
