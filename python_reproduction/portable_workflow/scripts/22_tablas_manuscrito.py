from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd


# ============================================================
# 1. CONFIGURACION
# ============================================================

inicio = perf_counter()

root = F20_ROOT
destino = F20_OUTPUT

archivo_egresos = destino / "F20_Egresos_python.csv"

archivo_analitico = (
    destino / "F20_seleccion_analitica_python.csv"
)

archivo_stata = (
    root
    / "elegibilidad y auditoría de la población analítica"
    / "F20_auditoria_covariables_v1.dta"
)

for ruta in [
    archivo_egresos,
    archivo_analitico,
    archivo_stata
]:

    if not ruta.is_file():
        raise FileNotFoundError(ruta)


# ============================================================
# 2. RECUPERACION DE VARIABLES ADMINISTRATIVAS
# ============================================================

variables_originales = [
    "id_insp",
    "clues",
    "derhab",
    "entidad",
    "cedocve",
    "tuhpsiq",
    "indigena",
    "habla_leng",
    "edo_conyuk",
    "proced",
    "vez"
]

egresos = pd.read_csv(
    archivo_egresos,
    usecols=variables_originales,
    dtype=str,
    keep_default_na=False
)

variables_analiticas = [
    "id_insp",
    "elegible",
    "anio",
    "edad_anios",
    "sexo_n",
    "estancia_dias",
    "posicion_f20",
    "multimorb_fisica",
    "n_enfermedades_fisicas",
    "carga_mm",
    "defuncion_audit"
]

datos = pd.read_csv(
    archivo_analitico,
    usecols=variables_analiticas,
    dtype={"id_insp": str}
)

if not egresos["id_insp"].is_unique:
    raise ValueError("Identificadores duplicados en egresos")

if not datos["id_insp"].is_unique:
    raise ValueError("Identificadores duplicados en base analitica")

if set(egresos["id_insp"]) != set(datos["id_insp"]):
    raise ValueError("Discordancia de identificadores")

datos = datos.merge(
    egresos,
    on="id_insp",
    how="left",
    validate="one_to_one"
)

print("=" * 60)
print("INTEGRACION ADMINISTRATIVA")
print("=" * 60)

print("Egresos:", len(datos))


# ============================================================
# 3. RECODIFICACION DE VARIABLES
# ============================================================

def numerica(serie):

    return pd.to_numeric(
        serie.astype(str).str.strip(),
        errors="coerce"
    ).astype(float)


# Derechohabiencia:
# B = IMSS Bienestar
# G = Gratuidad
# P = Oportunidades

datos["derhab_n"] = numerica(
    datos["derhab"]
    .str.strip()
    .replace({
        "B": "101",
        "G": "102",
        "P": "103"
    })
)

for variable in [
    "entidad",
    "cedocve",
    "tuhpsiq",
    "indigena",
    "habla_leng",
    "edo_conyuk",
    "proced",
    "vez"
]:

    datos[f"{variable}_n"] = numerica(
        datos[variable]
    )


# ============================================================
# 4. ENTIDAD DE OCURRENCIA SEGUN CLUES
# ============================================================

mapa_clues = {
    "AS": 1,
    "BC": 2,
    "BS": 3,
    "CC": 4,
    "CL": 5,
    "CM": 6,
    "CS": 7,
    "CH": 8,
    "DF": 9,
    "DG": 10,
    "GT": 11,
    "GR": 12,
    "HG": 13,
    "JC": 14,
    "MC": 15,
    "MN": 16,
    "MS": 17,
    "NT": 18,
    "NL": 19,
    "OC": 20,
    "PL": 21,
    "QT": 22,
    "QR": 23,
    "SP": 24,
    "SL": 25,
    "SR": 26,
    "TC": 27,
    "TS": 28,
    "TL": 29,
    "VZ": 30,
    "YN": 31,
    "ZS": 32
}

datos["entidad_clues"] = datos["clues"].str[:2]

datos["entidad_ocurrencia"] = (
    datos["entidad_clues"].map(mapa_clues)
)

if datos["entidad_ocurrencia"].isna().any():

    print(
        datos.loc[
            datos["entidad_ocurrencia"].isna(),
            "entidad_clues"
        ].value_counts()
    )

    raise ValueError("Prefijos CLUES no reconocidos")

datos["discordancia_geo"] = (
    datos["cedocve_n"]
    != datos["entidad_ocurrencia"]
).astype(int)


# ============================================================
# 5. CALIDAD DE VARIABLES ADMINISTRATIVAS
# ============================================================

datos["desc_sexo"] = (
    ~datos["sexo_n"].isin([1, 2])
).astype(int)

datos["desc_derhab"] = (
    datos["derhab_n"].isin([9, 99])
    | datos["derhab_n"].isna()
).astype(int)

datos["desc_residencia"] = (
    datos["entidad_n"].isin([77, 88, 99])
    | datos["entidad_n"].isna()
).astype(int)

datos["desc_ocurrencia"] = (
    ~datos["cedocve_n"].between(1, 32)
).astype(int)

datos["desc_conyugal"] = (
    ~datos["edo_conyuk_n"].between(1, 6)
).astype(int)

datos["desc_indigena"] = (
    ~datos["indigena_n"].isin([1, 2])
).astype(int)

datos["desc_lengua"] = (
    ~datos["habla_leng_n"].isin([1, 2])
).astype(int)

datos["desc_proced"] = (
    ~datos["proced_n"].between(1, 4)
).astype(int)

datos["desc_vez"] = (
    ~datos["vez_n"].isin([1, 2])
).astype(int)


# ============================================================
# 6. VALIDACION CRUZADA PYTHON-STATA
# ============================================================

variables_validacion = [
    "derhab_n",
    "entidad_n",
    "cedocve_n",
    "tuhpsiq_n",
    "indigena_n",
    "habla_leng_n",
    "edo_conyuk_n",
    "proced_n",
    "vez_n",
    "entidad_clues",
    "entidad_ocurrencia",
    "discordancia_geo",
    "desc_sexo",
    "desc_derhab",
    "desc_residencia",
    "desc_ocurrencia",
    "desc_conyugal",
    "desc_indigena",
    "desc_lengua",
    "desc_proced",
    "desc_vez"
]

stata = pd.read_stata(
    archivo_stata,
    columns=["id_insp"] + variables_validacion,
    convert_categoricals=False
)

stata["id_insp"] = stata["id_insp"].astype(str)

if not stata["id_insp"].is_unique:
    raise ValueError("Identificadores Stata duplicados")

if set(datos["id_insp"]) != set(stata["id_insp"]):
    raise ValueError("Identificadores Python-Stata discordantes")

python = datos.set_index("id_insp").sort_index()

stata = stata.set_index("id_insp").sort_index()

resultados = []

print("\n" + "=" * 60)
print("VALIDACION CRUZADA PYTHON-STATA")
print("=" * 60)

for variable in variables_validacion:

    a = python[variable]
    b = stata[variable]

    iguales = (
        a.eq(b)
        | (a.isna() & b.isna())
    ).fillna(False)

    discordancias = int((~iguales).sum())

    resultados.append({
        "variable": variable,
        "comparaciones": len(a),
        "discordancias": discordancias
    })

    print(
        variable,
        "| Discordancias:",
        discordancias
    )

    if discordancias:

        detalle = pd.DataFrame({
            "python": a.loc[~iguales],
            "stata": b.loc[~iguales]
        })

        print(
            detalle.value_counts(
                dropna=False
            ).head(10)
        )

validacion = pd.DataFrame(resultados)

validacion.to_csv(
    destino / "F20_validacion_administrativa_python.csv",
    index=False
)

total_discordancias = validacion["discordancias"].sum()

print(
    "\nTotal de comparaciones:",
    validacion["comparaciones"].sum()
)

print("Total de discordancias:", total_discordancias)

if total_discordancias:
    raise ValueError(
        "Existen variables administrativas discordantes"
    )


# ============================================================
# 7. AUDITORIA GEOGRAFICA
# ============================================================

elegibles = datos.loc[
    datos["elegible"] == 1
].copy()

if len(elegibles) != 91794:
    raise ValueError("Poblacion elegible incorrecta")

print("\n" + "=" * 60)
print("AUDITORIA GEOGRAFICA")
print("=" * 60)

print("Entidades:", elegibles["entidad_ocurrencia"].nunique())

print(
    "Discordancias geograficas:",
    elegibles["discordancia_geo"].sum()
)

print(
    "Porcentaje:",
    100 * elegibles["discordancia_geo"].mean()
)

assert elegibles["entidad_ocurrencia"].nunique() == 32

assert elegibles["discordancia_geo"].sum() == 5801

discordantes = elegibles.loc[
    elegibles["discordancia_geo"] == 1
]

print(
    pd.crosstab(
        discordantes["cedocve_n"],
        discordantes["entidad_ocurrencia"]
    )
)

auditoria_geo = (
    discordantes.groupby(
        ["anio", "cedocve_n", "entidad_ocurrencia"]
    )
    .size()
    .reset_index(name="egresos")
)

auditoria_geo.to_csv(
    destino / "F20_auditoria_geografica_python.csv",
    index=False
)


# ============================================================
# 8. ETIQUETAS PARA TABLAS
# ============================================================

etiquetas = {

    "sexo_n": {
        1: "Male",
        2: "Female",
        9: "Unspecified"
    },

    "posicion_f20": {
        1: "Primary diagnosis only",
        2: "Secondary diagnosis only",
        3: "Both diagnostic positions"
    },

    "derhab_n": {
        0: "None",
        1: "IMSS",
        2: "ISSSTE",
        3: "PEMEX",
        4: "SEDENA",
        5: "SEMAR",
        6: "State government",
        7: "Private insurance",
        8: "Seguro Popular",
        9: "Unknown",
        10: "Other",
        11: "INSABI",
        12: "PROSPERA",
        13: "ISSFAM",
        14: "OPD IMSS Bienestar",
        99: "Unspecified",
        101: "IMSS Bienestar",
        102: "Gratuidad",
        103: "Oportunidades"
    },

    "proced_n": {
        1: "Outpatient consultation",
        2: "Emergency department",
        3: "Referral",
        4: "Other",
        6: "Pathological nursery",
        9: "Unspecified"
    },

    "tuhpsiq_n": {
        -1: "Not applicable",
        1: "Continuous hospitalization",
        2: "Partial hospitalization",
        3: "Special care unit"
    },

    "vez_n": {
        1: "First admission for primary condition",
        2: "Subsequent admission",
        9: "Unspecified"
    },

    "indigena_n": {
        1: "Yes",
        2: "No",
        3: "No response",
        4: "Unknown",
        9: "Unspecified"
    },

    "carga_mm": {
        0: "No physical chronic conditions",
        1: "One physical chronic condition",
        2: "Two or more physical chronic conditions"
    },

    "defuncion_audit": {
        0: "Discharged alive",
        1: "In-hospital death"
    }
}

estados = [
    "Aguascalientes",
    "Baja California",
    "Baja California Sur",
    "Campeche",
    "Coahuila",
    "Colima",
    "Chiapas",
    "Chihuahua",
    "Mexico City",
    "Durango",
    "Guanajuato",
    "Guerrero",
    "Hidalgo",
    "Jalisco",
    "State of Mexico",
    "Michoacan",
    "Morelos",
    "Nayarit",
    "Nuevo Leon",
    "Oaxaca",
    "Puebla",
    "Queretaro",
    "Quintana Roo",
    "San Luis Potosi",
    "Sinaloa",
    "Sonora",
    "Tabasco",
    "Tamaulipas",
    "Tlaxcala",
    "Veracruz",
    "Yucatan",
    "Zacatecas"
]

etiquetas["entidad_ocurrencia"] = dict(
    enumerate(estados, start=1)
)


# ============================================================
# 9. TABLA DESCRIPTIVA CATEGORICA
# ============================================================

grupos = {
    "Total": elegibles,
    "Without multimorbidity": elegibles.loc[
        elegibles["multimorb_fisica"] == 0
    ],
    "With multimorbidity": elegibles.loc[
        elegibles["multimorb_fisica"] == 1
    ]
}

filas_categoricas = []

for variable, diccionario in etiquetas.items():

    codigos = sorted(
        elegibles[variable].dropna().unique()
    )

    if elegibles[variable].isna().any():
        codigos.append(np.nan)

    for codigo in codigos:

        categoria = (
            "Missing"
            if pd.isna(codigo)
            else diccionario.get(
                codigo,
                str(codigo)
            )
        )

        for nombre, grupo in grupos.items():

            mascara = (
                grupo[variable].isna()
                if pd.isna(codigo)
                else grupo[variable].eq(codigo)
            )

            n = int(mascara.sum())

            filas_categoricas.append({
                "variable": variable,
                "codigo": codigo,
                "categoria": categoria,
                "grupo": nombre,
                "n": n,
                "denominador": len(grupo),
                "porcentaje": 100 * n / len(grupo)
            })

categoricas = pd.DataFrame(filas_categoricas)

categoricas.to_csv(
    destino / "F20_descriptivos_administrativos_python.csv",
    index=False
)


# ============================================================
# 10. TABLA 1 DEL MANUSCRITO
# ============================================================

filas_tabla1 = []

fila = {
    "Characteristic": "Hospitalizations"
}

for nombre, grupo in grupos.items():
    fila[nombre] = f"{len(grupo):,}"

filas_tabla1.append(fila)


for variable, nombre_variable, medida in [

    ("edad_anios", "Age, years", "mean_sd"),

    ("edad_anios", "Age, years", "median_iqr"),

    ("estancia_dias", "Length of stay, days", "median_iqr")

]:

    fila = {
        "Characteristic": (
            nombre_variable
            + (
                ", mean (SD)"
                if medida == "mean_sd"
                else ", median (IQR)"
            )
        )
    }

    for nombre, grupo in grupos.items():

        x = grupo[variable].dropna().to_numpy()

        if medida == "mean_sd":

            fila[nombre] = (
                f"{x.mean():.2f} "
                f"({x.std(ddof=1):.2f})"
            )

        else:

            p25, p50, p75 = np.quantile(
                x,
                [0.25, 0.50, 0.75],
                method="averaged_inverted_cdf"
            )

            fila[nombre] = (
                f"{p50:g} ({p25:g}-{p75:g})"
            )

    filas_tabla1.append(fila)


variables_tabla1 = [

    ("sexo_n", "Sex"),
    ("posicion_f20", "Diagnostic position"),
    ("derhab_n", "Health insurance"),
    ("proced_n", "Admission source"),
    ("tuhpsiq_n", "Type of psychiatric unit"),
    ("vez_n", "Admission history"),
    ("indigena_n", "Indigenous self-identification"),
    ("carga_mm", "Physical chronic conditions"),
    ("defuncion_audit", "Hospital outcome")

]

for variable, encabezado in variables_tabla1:

    filas_tabla1.append({
        "Characteristic": encabezado,
        **{nombre: "" for nombre in grupos}
    })

    sub = categoricas.loc[
        categoricas["variable"] == variable
    ]

    for categoria in sub["categoria"].unique():

        fila = {
            "Characteristic": "   " + categoria
        }

        for nombre in grupos:

            registro = sub.loc[
                (sub["categoria"] == categoria)
                & (sub["grupo"] == nombre)
            ].iloc[0]

            fila[nombre] = (
                f"{registro['n']:,.0f} "
                f"({registro['porcentaje']:.2f}%)"
            )

        filas_tabla1.append(fila)

tabla1 = pd.DataFrame(filas_tabla1)

tabla1.to_csv(
    destino / "F20_Table_1_python.csv",
    index=False
)

print("\n" + "=" * 60)
print("TABLE 1. CHARACTERISTICS OF HOSPITALIZATIONS")
print("=" * 60)

print(tabla1.to_string(index=False))


# ============================================================
# 11. DISTRIBUCION POR ENTIDAD FEDERATIVA
# ============================================================

tabla_estados = (
    elegibles.groupby("entidad_ocurrencia")
    .agg(
        egresos=("id_insp", "size"),
        multimorbilidad=("multimorb_fisica", "sum"),
        defunciones=("defuncion_audit", "sum"),
        establecimientos=("clues", "nunique")
    )
    .reset_index()
)

tabla_estados["estado"] = (
    tabla_estados["entidad_ocurrencia"]
    .map(etiquetas["entidad_ocurrencia"])
)

tabla_estados["multimorbilidad_pct"] = (
    100 * tabla_estados["multimorbilidad"]
    / tabla_estados["egresos"]
)

tabla_estados["mortalidad_pct"] = (
    100 * tabla_estados["defunciones"]
    / tabla_estados["egresos"]
)

tabla_estados = tabla_estados.sort_values(
    "egresos",
    ascending=False
)

assert tabla_estados["egresos"].sum() == 91794
assert tabla_estados["multimorbilidad"].sum() == 2090
assert tabla_estados["defunciones"].sum() == 1145

tabla_estados.to_csv(
    destino / "F20_tabla_entidades_python.csv",
    index=False
)


# ============================================================
# 12. MORTALIDAD POR POSICION DIAGNOSTICA
# ============================================================

estratos = (
    elegibles.groupby(
        ["posicion_f20", "carga_mm"]
    )
    .agg(
        egresos=("id_insp", "size"),
        defunciones=("defuncion_audit", "sum")
    )
    .reset_index()
)

estratos["mortalidad_pct"] = (
    100 * estratos["defunciones"]
    / estratos["egresos"]
)

estratos.to_csv(
    destino / "F20_mortalidad_estratos_python.csv",
    index=False
)

print("\n" + "=" * 60)
print("MORTALIDAD POR ESTRATO DIAGNOSTICO")
print("=" * 60)

print(estratos.to_string(index=False))


# ============================================================
# 13. CALIDAD ADMINISTRATIVA SEGUN ANIO
# ============================================================

variables_calidad = [
    v for v in variables_validacion
    if v.startswith("desc_")
]

tablas_calidad = []

for nombre, base in [
    ("Initial cohort", datos),
    ("Eligible cohort", elegibles)
]:

    calidad = (
        base.groupby("anio")[variables_calidad]
        .mean()
        .mul(100)
        .reset_index()
    )

    calidad.insert(0, "poblacion", nombre)

    tablas_calidad.append(calidad)

calidad_anual = pd.concat(
    tablas_calidad,
    ignore_index=True
)

calidad_anual.to_csv(
    destino / "F20_calidad_administrativa_anual_python.csv",
    index=False
)


# ============================================================
# 14. CIERRE
# ============================================================

print("\n" + "=" * 60)
print("TABLAS Y AUDITORIA ADMINISTRATIVA FINALIZADAS")
print("=" * 60)

print("Variables validadas:", len(variables_validacion))

print(
    "Comparaciones individuales:",
    validacion["comparaciones"].sum()
)

print("Discordancias:", total_discordancias)

print("Egresos elegibles:", len(elegibles))

print("Archivos generados: 7")

print(
    "Tiempo:",
    round(perf_counter() - inicio, 2),
    "segundos"
)
