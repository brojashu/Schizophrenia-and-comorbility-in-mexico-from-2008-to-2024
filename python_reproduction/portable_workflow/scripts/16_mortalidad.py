from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
from pathlib import Path
import time

import pandas as pd
import numpy as np
import statsmodels.api as sm

from scipy.special import expit
from scipy.stats import norm

# ============================================================
# 16. MODELIZACION DE MORTALIDAD INTRAHOSPITALARIA
# SAEH Mexico, 2008-2024
# Version corregida: covarianza compatible con Stata
# ============================================================

inicio = time.time()

root = F20_ROOT
destino = F20_OUTPUT

archivo_referencia = (
    root / "epidemiología descriptiva y análisis de redes"
    / "F20_red_fisica_v1.dta"
)

Z95 = norm.ppf(0.975)

# 1. Recuperacion de la poblacion analitica

columnas = [
    "id_insp",
    "elegible",
    "clues",
    "edad_anios",
    "sexo_n",
    "anio",
    "posicion_f20",
    "multimorb_fisica",
    "defuncion_audit"
]

base = pd.read_csv(
    destino / "F20_seleccion_analitica_python.csv",
    usecols=columnas,
    dtype={
        "id_insp": "string",
        "clues": "string"
    }
)

poblacion = base.loc[
    base["elegible"].eq(1)
].copy()

comun = poblacion.loc[
    poblacion["sexo_n"].isin([1, 2])
].copy()

print("=" * 60)
print("POBLACION DE MORTALIDAD")
print("=" * 60)

print("Poblacion elegible:", len(poblacion))
print("Muestra comun:", len(comun))
print("Defunciones:", int(poblacion["defuncion_audit"].sum()))
print("Establecimientos:", poblacion["clues"].nunique())

# 2. Especificaciones de los modelos originales

especificaciones = [
    ("m0_total", 0, poblacion),
    ("m0", 0, comun),
    ("m1", 1, comun),
    ("m2", 2, comun),
    ("m3", 3, comun),
    ("m4_interaccion", 4, comun)
]

# 3. Validacion de muestras de Stata

variables_muestra = [
    "_est_mortalidad_" + nombre
    for nombre, nivel, datos in especificaciones
]

referencia = pd.read_stata(
    archivo_referencia,
    columns=[
        "id_insp",
        "clues",
        "hospital_id"
    ] + variables_muestra,
    convert_categoricals=False
)

referencia["id_insp"] = (
    referencia["id_insp"]
    .astype("string")
    .str.strip()
)

referencia = referencia.set_index("id_insp")

if not referencia.index.is_unique:
    raise ValueError("Identificadores duplicados en Stata")

if set(referencia.index) != set(poblacion["id_insp"]):
    raise ValueError("Discordancia en poblacion elegible")

print("\nVALIDACION DE MUESTRAS PYTHON-STATA")
print("=" * 60)

for nombre, nivel, datos in especificaciones:

    variable = "_est_mortalidad_" + nombre

    ids_stata = set(
        referencia.index[referencia[variable].eq(1)]
    )

    ids_python = set(datos["id_insp"])

    discordancias = len(
        ids_stata.symmetric_difference(ids_python)
    )

    print(
        nombre,
        "| Egresos:", len(ids_python),
        "| Discordancias:", discordancias
    )

    if discordancias > 0:
        raise ValueError(f"Muestra discordante: {nombre}")

# 4. Validacion del agrupamiento hospitalario

hospitales = referencia[
    ["clues", "hospital_id"]
].drop_duplicates()

if (
    hospitales["clues"].duplicated().any()
    or hospitales["hospital_id"].duplicated().any()
):
    raise ValueError("CLUES y hospital_id no equivalentes")

clues_stata = referencia.reindex(
    poblacion["id_insp"]
)["clues"].astype("string")

if not np.array_equal(
    poblacion["clues"].to_numpy(),
    clues_stata.to_numpy()
):
    raise ValueError("Discordancia de establecimientos")

# 5. Construccion de matrices de diseno

def construir_matriz(datos, nivel, exposicion=None):

    n = len(datos)

    if exposicion is None:
        mm = datos["multimorb_fisica"].to_numpy(dtype=float)
    else:
        mm = np.full(n, exposicion, dtype=float)

    columnas = [
        np.ones(n),
        mm
    ]

    nombres = [
        "_cons",
        "multimorb_fisica"
    ]

    # Edad, edad cuadratica y sexo

    if nivel >= 1:

        edad = datos["edad_anios"].to_numpy(dtype=float)

        sexo = datos["sexo_n"].eq(2).to_numpy(dtype=float)

        columnas.extend([
            edad,
            edad ** 2,
            sexo
        ])

        nombres.extend([
            "edad_anios",
            "edad_cuadratica",
            "sexo_femenino"
        ])

    # Año categorico, referencia 2008

    if nivel >= 2:

        for anio in range(2009, 2025):

            columnas.append(
                datos["anio"].eq(anio).to_numpy(dtype=float)
            )

            nombres.append(f"anio_{anio}")

    # Posicion diagnostica, referencia solo principal

    if nivel >= 3:

        pos2 = datos["posicion_f20"].eq(2).to_numpy(dtype=float)
        pos3 = datos["posicion_f20"].eq(3).to_numpy(dtype=float)

        columnas.extend([pos2, pos3])

        nombres.extend([
            "posicion_2",
            "posicion_3"
        ])

    # Interaccion multimorbilidad por posicion

    if nivel >= 4:

        columnas.extend([
            mm * pos2,
            mm * pos3
        ])

        nombres.extend([
            "mm_x_posicion_2",
            "mm_x_posicion_3"
        ])

    X = np.column_stack(columnas)

    if not np.isfinite(X).all():
        raise ValueError("Valores no finitos en matriz de diseño")

    return X, nombres


# 6. Regresion logistica con covarianza compatible con Stata

def ajustar_modelo(nombre, nivel, datos):

    X, nombres = construir_matriz(datos, nivel)

    y = datos["defuncion_audit"].to_numpy(dtype=float)

    if not np.isin(y, [0, 1]).all():
        raise ValueError("Desenlace no binario")

    if datos["clues"].isna().any():
        raise ValueError("Establecimientos ausentes")

    grupos = pd.factorize(datos["clues"])[0]

    G = len(np.unique(grupos))

    if G < 2:
        raise ValueError("Numero insuficiente de conglomerados")

    modelo = sm.Logit(y, X)

    resultado = modelo.fit(
        method="newton",
        maxiter=100,
        tol=1e-10,
        disp=False,
        cov_type="cluster",
        cov_kwds={
            "groups": grupos,
            "use_correction": False
        },
        use_t=False
    )

    if not resultado.mle_retvals["converged"]:
        raise ValueError(f"Modelo sin convergencia: {nombre}")

    beta = np.asarray(resultado.params)

    # Correccion de muestra finita empleada por Stata
    # para estimadores de maxima verosimilitud agrupados.
    #
    # Factor = G / (G - 1)

    covarianza_stata = (
        np.asarray(resultado.cov_params())
        * G / (G - 1)
    )

    se = np.sqrt(
        np.diag(covarianza_stata)
    )

    z = beta / se

    tabla = pd.DataFrame({
        "modelo": nombre,
        "variable": nombres,
        "beta": beta,
        "se_beta": se,
        "OR": np.exp(beta),
        "se_OR": np.exp(beta) * se,
        "IC95_inferior": np.exp(beta - Z95 * se),
        "IC95_superior": np.exp(beta + Z95 * se),
        "p_value": 2 * norm.sf(np.abs(z)),
        "N": len(datos),
        "clusters": G,
        "loglik": resultado.llf
    })

    return resultado, tabla, nombres, covarianza_stata


# 7. Ajuste de los seis modelos

modelos = {}
tablas = []

for nombre, nivel, datos in especificaciones:

    resultado, tabla, nombres, covarianza = ajustar_modelo(
        nombre,
        nivel,
        datos
    )

    modelos[nombre] = {
        "resultado": resultado,
        "nombres": nombres,
        "datos": datos,
        "covarianza": covarianza
    }

    tablas.append(tabla)

    print("\n" + "=" * 60)
    print("MODELO:", nombre)
    print("=" * 60)

    print("Observaciones:", len(datos))
    print("Log-verosimilitud:", resultado.llf)

    print(
        tabla.loc[
            tabla["variable"].eq("multimorb_fisica")
        ][[
            "variable",
            "OR",
            "se_OR",
            "IC95_inferior",
            "IC95_superior",
            "p_value"
        ]].to_string(index=False)
    )

resultados = pd.concat(
    tablas,
    ignore_index=True
)

# 8. Referencias originales recuperadas de Stata

resultados_stata = pd.DataFrame([

    ["m0_total", 6.446545, 0.9579016, -6023.2861],
    ["m0", 6.446109, 0.9578353, -6023.2186],
    ["m1", 2.436490, 0.4464744, -5208.5652],
    ["m2", 2.108357, 0.3460923, -5123.6037],
    ["m3", 0.8548164, 0.0939078, -4343.3615],
    ["m4_interaccion", 2.885192, 0.8589593, -4324.4081]

], columns=[
    "modelo",
    "OR_stata",
    "se_OR_stata",
    "loglik_stata"
])

comparacion = resultados.loc[
    resultados["variable"].eq("multimorb_fisica")
].merge(
    resultados_stata,
    on="modelo",
    validate="one_to_one"
)

comparacion["OR_concordante"] = np.isclose(
    comparacion["OR"],
    comparacion["OR_stata"],
    rtol=1e-5,
    atol=1e-7
)

comparacion["se_concordante"] = np.isclose(
    comparacion["se_OR"],
    comparacion["se_OR_stata"],
    rtol=1e-5,
    atol=1e-7
)

comparacion["loglik_concordante"] = np.isclose(
    comparacion["loglik"],
    comparacion["loglik_stata"],
    rtol=0,
    atol=1e-4
)

print("\nVALIDACION CRUZADA DE MODELOS")
print("=" * 60)

print(
    comparacion[[
        "modelo",
        "OR",
        "OR_stata",
        "se_OR",
        "se_OR_stata",
        "OR_concordante",
        "se_concordante",
        "loglik_concordante"
    ]].to_string(index=False)
)

# 9. Recuperacion del modelo de interaccion

modelo_m4 = modelos["m4_interaccion"]["resultado"]

beta = np.asarray(modelo_m4.params)

# Utilizar exclusivamente la covarianza corregida

covarianza = modelos["m4_interaccion"]["covarianza"]

# 10. Funcion para margenes predictivos

def estimar_margen(datos, exposicion):

    X, nombres = construir_matriz(
        datos,
        nivel=4,
        exposicion=exposicion
    )

    probabilidades = expit(X @ beta)

    margen = probabilidades.mean()

    gradiente = (
        X * (
            probabilidades
            * (1 - probabilidades)
        )[:, None]
    ).mean(axis=0)

    varianza = (
        gradiente
        @ covarianza
        @ gradiente
    )

    se = np.sqrt(varianza)

    # Intervalo en escala logit

    logit_p = np.log(
        margen / (1 - margen)
    )

    se_logit = se / (
        margen * (1 - margen)
    )

    inferior = expit(
        logit_p - Z95 * se_logit
    )

    superior = expit(
        logit_p + Z95 * se_logit
    )

    return margen, gradiente, se, inferior, superior


# 11. Probabilidades estandarizadas y contrastes

margenes = []
contrastes = []

for posicion in [1, 2, 3]:

    estrato = comun.loc[
        comun["posicion_f20"].eq(posicion)
    ]

    m0, g0, se0, li0, ls0 = estimar_margen(estrato, 0)
    m1, g1, se1, li1, ls1 = estimar_margen(estrato, 1)

    for exposicion, margen, se, li, ls in [
        (0, m0, se0, li0, ls0),
        (1, m1, se1, li1, ls1)
    ]:

        margenes.append({
            "posicion_f20": posicion,
            "multimorb_fisica": exposicion,
            "probabilidad": margen,
            "se": se,
            "IC95_inferior": li,
            "IC95_superior": ls
        })

    # Diferencia absoluta de riesgos

    rd = m1 - m0

    gradiente_rd = g1 - g0

    se_rd = np.sqrt(
        gradiente_rd
        @ covarianza
        @ gradiente_rd
    )

    # Razon de riesgos estandarizada

    rr = m1 / m0

    gradiente_log_rr = (
        g1 / m1 - g0 / m0
    )

    se_log_rr = np.sqrt(
        gradiente_log_rr
        @ covarianza
        @ gradiente_log_rr
    )

    contrastes.append({
        "posicion_f20": posicion,

        "RD": rd,

        "RD_IC95_inferior": rd - Z95 * se_rd,
        "RD_IC95_superior": rd + Z95 * se_rd,

        "RR": rr,

        "RR_IC95_inferior": np.exp(
            np.log(rr) - Z95 * se_log_rr
        ),

        "RR_IC95_superior": np.exp(
            np.log(rr) + Z95 * se_log_rr
        )
    })

margenes = pd.DataFrame(margenes)

contrastes = pd.DataFrame(contrastes)

print("\nPROBABILIDADES ESTANDARIZADAS")
print("=" * 60)

print(
    margenes.round(8).to_string(index=False)
)

print("\nCONTRASTES ESTANDARIZADOS")
print("=" * 60)

print(
    contrastes.round(8).to_string(index=False)
)

# 12. Validacion de margenes originales

referencia_margenes = pd.DataFrame([

    [1, 0, 0.0032817],
    [1, 1, 0.0093357],

    [2, 0, 0.0891460],
    [2, 1, 0.0680461],

    [3, 0, 0.0034914],
    [3, 1, 0.0619959]

], columns=[
    "posicion_f20",
    "multimorb_fisica",
    "probabilidad_stata"
])

validacion_margenes = margenes.merge(
    referencia_margenes,
    on=[
        "posicion_f20",
        "multimorb_fisica"
    ],
    validate="one_to_one"
)

validacion_margenes["concordante"] = np.isclose(
    validacion_margenes["probabilidad"],
    validacion_margenes["probabilidad_stata"],
    rtol=0,
    atol=1e-6
)

print("\nVALIDACION DE MARGENES")
print("=" * 60)

print(
    validacion_margenes[[
        "posicion_f20",
        "multimorb_fisica",
        "probabilidad",
        "probabilidad_stata",
        "concordante"
    ]].to_string(index=False)
)

# 13. Validacion de razones de riesgo

referencia_rr = pd.DataFrame({
    "posicion_f20": [1, 2, 3],

    "RR_stata": [
        2.844763,
        0.7633108,
        17.75692
    ]
})

validacion_rr = contrastes.merge(
    referencia_rr,
    on="posicion_f20",
    validate="one_to_one"
)

validacion_rr["concordante"] = np.isclose(
    validacion_rr["RR"],
    validacion_rr["RR_stata"],
    rtol=1e-5,
    atol=1e-6
)

print("\nVALIDACION DE RAZONES DE RIESGO")
print("=" * 60)

print(
    validacion_rr[[
        "posicion_f20",
        "RR",
        "RR_stata",
        "concordante"
    ]].to_string(index=False)
)

# 14. Exportacion de estimaciones

resultados.to_csv(
    destino / "F20_mortalidad_modelos_python.csv",
    index=False
)

comparacion.to_csv(
    destino / "F20_mortalidad_validacion_python.csv",
    index=False
)

margenes.to_csv(
    destino / "F20_mortalidad_margins_python.csv",
    index=False
)

contrastes.to_csv(
    destino / "F20_mortalidad_contrastes_python.csv",
    index=False
)

# 15. Estado final de validacion

modelos_validos = (
    comparacion[[
        "OR_concordante",
        "se_concordante",
        "loglik_concordante"
    ]].all().all()
    and len(comparacion) == 6
)

margenes_validos = (
    validacion_margenes["concordante"].all()
    and len(validacion_margenes) == 6
)

rr_validos = (
    validacion_rr["concordante"].all()
    and len(validacion_rr) == 3
)

print("\n" + "=" * 60)
print("ESTADO DE VALIDACION")
print("=" * 60)

print("Modelos concordantes:", modelos_validos)
print("Margenes concordantes:", margenes_validos)
print("RR concordantes:", rr_validos)

print(f"Tiempo: {time.time() - inicio:.2f} segundos")

if not (
    modelos_validos
    and margenes_validos
    and rr_validos
):
    raise ValueError(
        "Existen estimaciones pendientes de validacion"
    )

print("\nMODELOS DE MORTALIDAD VALIDADOS")
