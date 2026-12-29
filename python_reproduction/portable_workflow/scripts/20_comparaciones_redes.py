from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

inicio = perf_counter()

# ============================================================
# 01. RUTAS
# ============================================================

root = F20_ROOT
destino = F20_OUTPUT

umbrales = [3, 5, 10]


def localizar(nombre):

    archivos = list(root.rglob(nombre))

    if len(archivos) != 1:

        raise ValueError(
            f"Se encontraron {len(archivos)} archivos: {nombre}"
        )

    return archivos[0]


# ============================================================
# 02. CARGA DE RESULTADOS PYTHON Y R
# ============================================================

archivo_enlaces = (
    destino / "F20_enlaces_32_python.csv"
)

archivo_centralidad = (
    destino / "F20_network_centrality_sensitivity_python.csv"
)

archivo_comunidades = (
    destino / "F20_network_communities_sensitivity_python.csv"
)

archivo_coasignacion = (
    destino / "F20_leiden_coasignacion_python.csv"
)

archivo_referencia = localizar(
    "F20_network_comparison_sensitivity.csv"
)

archivo_coasignacion_R = localizar(
    "Figure_S1_Coassignment_matrix.csv"
)

enlaces = pd.read_csv(archivo_enlaces)

centralidad = pd.read_csv(archivo_centralidad)

comunidades = pd.read_csv(archivo_comunidades)

referencia_R = pd.read_csv(archivo_referencia)

metricas = [
    "degree",
    "strength",
    "betweenness",
    "eigenvector"
]

print("=" * 60)
print("ARCHIVOS LOCALIZADOS")
print("=" * 60)

for archivo in [

    archivo_enlaces,
    archivo_centralidad,
    archivo_comunidades,
    archivo_coasignacion,
    archivo_referencia,
    archivo_coasignacion_R

]:

    if not archivo.is_file():
        raise FileNotFoundError(archivo)

    print(archivo.name)

if centralidad.duplicated(
    ["threshold", "disease"]
).any():

    raise ValueError("Centralidad duplicada")

if comunidades.duplicated(
    ["threshold", "disease"]
).any():

    raise ValueError("Membresias duplicadas")


# ============================================================
# 03. RECONSTRUCCION DE CONJUNTOS DE ARISTAS
# ============================================================

aristas = {}

nodos = {}

print("\n" + "=" * 60)
print("RECONSTRUCCION DE REDES")
print("=" * 60)

for umbral in umbrales:

    seleccion = enlaces.loc[

        enlaces["coocurrencias"].ge(umbral)

        & enlaces["q_value"].lt(0.05)

        & enlaces["lift"].gt(1)

    ].copy()

    pares = set()

    for a, b in zip(

        seleccion["enfermedad1"],

        seleccion["enfermedad2"]

    ):

        if a == b:

            raise ValueError("Autoenlace inesperado")

        pares.add(
            tuple(sorted([a, b]))
        )

    if len(pares) != len(seleccion):

        raise ValueError("Aristas duplicadas")

    aristas[umbral] = pares

    nodos[umbral] = {

        enfermedad

        for par in pares

        for enfermedad in par

    }

    c = centralidad.loc[
        centralidad["threshold"].eq(umbral)
    ]

    nodos_centralidad = set(

        c.loc[
            c["degree"].gt(0),
            "disease"
        ]

    )

    if nodos[umbral] != nodos_centralidad:

        raise ValueError(
            f"Nodos discordantes en umbral {umbral}"
        )

    membresia = comunidades.loc[
        comunidades["threshold"].eq(umbral)
    ]

    if set(membresia["disease"]) != nodos[umbral]:

        raise ValueError(
            f"Membresia discordante en umbral {umbral}"
        )

    print(

        f"Umbral {umbral}",

        "| Nodos activos:", len(nodos[umbral]),

        "| Aristas:", len(aristas[umbral])

    )


# ============================================================
# 04. INDICE DE RAND AJUSTADO
# ============================================================

def ari(m1, m2):

    tabla = pd.crosstab(

        pd.Series(m1),

        pd.Series(m2)

    ).to_numpy(dtype=float)

    def pares(x):

        return x * (x - 1) / 2

    n = tabla.sum()

    if n < 2:

        raise ValueError("ARI no estimable")

    suma_celdas = pares(tabla).sum()

    suma_filas = pares(
        tabla.sum(axis=1)
    ).sum()

    suma_columnas = pares(
        tabla.sum(axis=0)
    ).sum()

    esperado = (

        suma_filas

        * suma_columnas

        / pares(n)

    )

    maximo = (

        suma_filas + suma_columnas

    ) / 2

    denominador = maximo - esperado

    if np.isclose(denominador, 0):

        return 1.0

    return (

        suma_celdas - esperado

    ) / denominador


def top10(umbral):

    datos = centralidad.loc[
        centralidad["threshold"].eq(umbral)
    ]

    ordenado = datos.sort_values(

        ["strength", "disease"],

        ascending=[False, True]

    )

    return set(
        ordenado.head(10)["disease"]
    )


# ============================================================
# 05. COMPARACION CONTRA LA RED PRINCIPAL
# ============================================================

resultados = []

u_ref = 5

for u_alt in [3, 10]:

    comunes = sorted(

        nodos[u_ref] & nodos[u_alt]

    )

    union_nodos = (

        nodos[u_ref] | nodos[u_alt]

    )

    comunes_aristas = (

        aristas[u_ref] & aristas[u_alt]

    )

    union_aristas = (

        aristas[u_ref] | aristas[u_alt]

    )

    c_ref = centralidad.loc[

        centralidad["threshold"].eq(u_ref)

    ].set_index("disease").loc[comunes]

    c_alt = centralidad.loc[

        centralidad["threshold"].eq(u_alt)

    ].set_index("disease").loc[comunes]

    m_ref = comunidades.loc[

        comunidades["threshold"].eq(u_ref)

    ].set_index("disease").loc[
        comunes, "community"
    ]

    m_alt = comunidades.loc[

        comunidades["threshold"].eq(u_alt)

    ].set_index("disease").loc[
        comunes, "community"
    ]

    fila = {

        "threshold_reference": u_ref,

        "threshold_alternative": u_alt,

        "common_active_nodes": len(comunes),

        "node_jaccard": (

            len(comunes) / len(union_nodos)

        ),

        "common_edges": len(comunes_aristas),

        "edge_jaccard": (

            len(comunes_aristas) / len(union_aristas)

        )

    }

    for metrica in metricas:

        correlacion = spearmanr(

            c_ref[metrica].to_numpy(),

            c_alt[metrica].to_numpy()

        ).statistic

        fila[
            f"spearman_{metrica}"
        ] = correlacion

    fila["top10_strength_overlap"] = len(

        top10(u_ref) & top10(u_alt)

    )

    fila["community_ARI"] = ari(

        m_ref.to_numpy(),

        m_alt.to_numpy()

    )

    resultados.append(fila)

resultados = pd.DataFrame(resultados)

print("\n" + "=" * 60)
print("COMPARACION ENTRE REDES")
print("=" * 60)

print(
    resultados.to_string(index=False)
)


# ============================================================
# 06. VALIDACION CONTRA R
# ============================================================

comparacion = resultados.merge(

    referencia_R,

    on=[

        "threshold_reference",

        "threshold_alternative"

    ],

    how="outer",

    validate="one_to_one",

    suffixes=("_python", "_R"),

    indicator=True

)

if not comparacion["_merge"].eq("both").all():

    raise ValueError(
        "Comparaciones ausentes en Python o R"
    )

variables = [

    columna

    for columna in resultados.columns

    if columna not in [

        "threshold_reference",

        "threshold_alternative"

    ]

]

validacion = []

for _, fila in comparacion.iterrows():

    for variable in variables:

        py = fila[f"{variable}_python"]

        r = fila[f"{variable}_R"]

        validacion.append({

            "threshold_reference":
                fila["threshold_reference"],

            "threshold_alternative":
                fila["threshold_alternative"],

            "metrica": variable,

            "python": py,

            "R": r,

            "diferencia": py - r,

            "concordante": bool(

                np.isclose(

                    py,

                    r,

                    atol=1e-8,

                    rtol=1e-8

                )

            )

        })

validacion = pd.DataFrame(validacion)

print("\n" + "=" * 60)
print("VALIDACION PYTHON-R")
print("=" * 60)

print(
    validacion.to_string(index=False)
)

print(

    "\nComparaciones:",

    len(validacion)

)

print(

    "Discordancias:",

    int(
        (~validacion["concordante"]).sum()
    )

)

# Guardar primero las comparaciones ya verificadas.

resultados.to_csv(

    destino / "F20_network_comparison_sensitivity_python.csv",

    index=False

)

validacion.to_csv(

    destino / "F20_network_comparison_validation_python.csv",

    index=False

)

redes_ok = bool(

    validacion["concordante"].all()

)

if not redes_ok:

    raise ValueError(
        "Comparaciones de redes discordantes"
    )


# ============================================================
# 07. MATRICES DE COASIGNACION
# ============================================================

print("\n" + "=" * 60)
print("COASIGNACION DE COMUNIDADES")
print("=" * 60)

matriz_py = pd.read_csv(

    archivo_coasignacion,

    index_col=0

)

matriz_R = pd.read_csv(

    archivo_coasignacion_R,

    index_col=0

)


# ============================================================
# 08. HOMOLOGACION DE ETIQUETAS
# ============================================================

# Correspondencias originales recuperadas
# de R2DatosMexxa.R para la Figura S1.

etiquetas_R = {

    "Hypertension": "mm_hta",

    "Diabetes mellitus": "mm_dm",

    "Obesity": "mm_obesidad",

    "Dyslipidemia": "mm_dislipidemia",

    "Chronic kidney disease": "mm_erc",

    "Heart failure": "mm_ic",

    "Ischemic heart disease": "mm_isquemica",

    "Atrial fibrillation": "mm_fa",

    "Cerebrovascular disease": "mm_ecv",

    "COPD": "mm_epoc",

    "Asthma": "mm_asma",

    "Epilepsy": "mm_epilepsia",

    "Parkinson's disease": "mm_parkinson",

    "Thyroid disorders": "mm_tiroides",

    "Liver disease": "mm_hepatica",

    "HIV infection": "mm_vih",

    "Solid malignancies": "mm_neo_solido",

    "Inflammatory arthritis": "mm_artritis_inflam",

    "Osteoarthritis": "mm_osteoartritis",

    "Chronic anemia": "mm_anemia_cronica",

    "Tuberculosis": "mm_tuberculosis",

    "Valvular heart disease": "mm_valvulopatia"

}


def homologar_matriz(matriz):

    matriz = matriz.copy()

    matriz.index = (
        matriz.index.astype(str).str.strip()
    )

    matriz.columns = (
        matriz.columns.astype(str).str.strip()
    )

    matriz = matriz.rename(

        index=etiquetas_R,

        columns=etiquetas_R

    )

    if not matriz.index.is_unique:

        raise ValueError("Filas duplicadas")

    if not matriz.columns.is_unique:

        raise ValueError("Columnas duplicadas")

    return matriz


matriz_py = homologar_matriz(matriz_py)

matriz_R = homologar_matriz(matriz_R)

enfermedades = sorted(nodos[5])

print(

    "Etiquetas Python:",

    len(matriz_py.index)

)

print(

    "Etiquetas R:",

    len(matriz_R.index)

)

for nombre, matriz in [

    ("Python", matriz_py),

    ("R", matriz_R)

]:

    faltantes = set(enfermedades) - set(matriz.index)

    adicionales = set(matriz.index) - set(enfermedades)

    if faltantes or adicionales:

        print("Matriz:", nombre)

        print("Etiquetas faltantes:", faltantes)

        print("Etiquetas adicionales:", adicionales)

        raise ValueError(
            "Filas de coasignacion incorrectas"
        )

    if set(matriz.columns) != set(enfermedades):

        raise ValueError(
            f"Columnas incorrectas en {nombre}"
        )

P = matriz_py.loc[

    enfermedades,

    enfermedades

].to_numpy(dtype=float)

R = matriz_R.loc[

    enfermedades,

    enfermedades

].to_numpy(dtype=float)

print("Dimensiones Python:", P.shape)

print("Dimensiones R:", R.shape)


# ============================================================
# 09. VALIDACION MATEMATICA DE MATRICES
# ============================================================

for nombre, matriz in [

    ("Python", P),

    ("R", R)

]:

    if matriz.shape != (22, 22):

        raise ValueError(
            f"Dimensiones incorrectas: {nombre}"
        )

    if not np.isfinite(matriz).all():

        raise ValueError(
            f"Valores no finitos: {nombre}"
        )

    if not np.allclose(matriz, matriz.T):

        raise ValueError(
            f"Matriz no simetrica: {nombre}"
        )

    if not np.allclose(np.diag(matriz), 1):

        raise ValueError(
            f"Diagonal incorrecta: {nombre}"
        )

    if matriz.min() < 0 or matriz.max() > 1:

        raise ValueError(
            f"Probabilidades incorrectas: {nombre}"
        )

    print(
        f"Propiedades matematicas {nombre}: Correctas"
    )


# ============================================================
# 10. ESTABILIDAD DE PARES
# ============================================================

def clasificar(valor):

    if np.isclose(valor, 0):

        return "Siempre separados"

    if np.isclose(valor, 1):

        return "Siempre juntos"

    return "Inestable"


pares = []

for i in range(len(enfermedades)):

    for j in range(i + 1, len(enfermedades)):

        estado_py = clasificar(P[i, j])

        estado_R = clasificar(R[i, j])

        pares.append({

            "enfermedad1": enfermedades[i],

            "enfermedad2": enfermedades[j],

            "coasignacion_python": P[i, j],

            "coasignacion_R": R[i, j],

            "diferencia": P[i, j] - R[i, j],

            "estado_python": estado_py,

            "estado_R": estado_R,

            "estado_concordante": (

                estado_py == estado_R

            ),

            "probabilidad_concordante": bool(

                np.isclose(

                    P[i, j],

                    R[i, j],

                    atol=1e-8,

                    rtol=1e-8

                )

            )

        })

pares = pd.DataFrame(pares)

if len(pares) != 231:

    raise ValueError(
        "Numero incorrecto de pares unicos"
    )

print("\n" + "=" * 60)
print("ESTABILIDAD DE PARES")
print("=" * 60)

print("Enfermedades:", len(enfermedades))

print("Pares comparables:", len(pares))

print("\nEstabilidad Python:")

print(
    pares["estado_python"].value_counts()
)

print("\nEstabilidad R:")

print(
    pares["estado_R"].value_counts()
)

print("\nTABLA DE CONCORDANCIA")

print(

    pd.crosstab(

        pares["estado_python"],

        pares["estado_R"],

        margins=True

    )

)

print(

    "\nConcordancia de clasificacion (%):",

    100 * pares["estado_concordante"].mean()

)

print(

    "Concordancia numerica exacta dentro de tolerancia (%):",

    100 * pares["probabilidad_concordante"].mean()

)

print(

    "Diferencia absoluta media:",

    pares["diferencia"].abs().mean()

)

print(

    "Diferencia absoluta maxima:",

    pares["diferencia"].abs().max()

)

print(

    "Spearman de coasignacion:",

    spearmanr(

        pares["coasignacion_python"],

        pares["coasignacion_R"]

    ).statistic

)


# ============================================================
# 11. PARES DISCORDANTES
# ============================================================

discordantes = pares.loc[

    ~pares["estado_concordante"]

]

print("\n" + "=" * 60)
print("DISCORDANCIAS DE CLASIFICACION")
print("=" * 60)

print("Total:", len(discordantes))

if len(discordantes):

    print(
        discordantes.to_string(index=False)
    )

else:

    print(
        "No existen discordancias de clasificacion"
    )


# ============================================================
# 12. EXPORTACION
# ============================================================

pares.to_csv(

    destino / "F20_coassignation_comparison_python.csv",

    index=False

)

discordantes.to_csv(

    destino / "F20_coassignation_disagreement_python.csv",

    index=False

)

pd.DataFrame(

    P,

    index=enfermedades,

    columns=enfermedades

).to_csv(

    destino / "F20_coassignation_matrix_aligned_python.csv"

)

pd.DataFrame(

    R,

    index=enfermedades,

    columns=enfermedades

).to_csv(

    destino / "F20_coassignation_matrix_aligned_R.csv"

)


# ============================================================
# 13. ESTADO FINAL
# ============================================================

coasignacion_ok = bool(

    pares["estado_concordante"].all()

)

probabilidades_ok = bool(

    pares["probabilidad_concordante"].all()

)

print("\n" + "=" * 60)
print("ESTADO FINAL")
print("=" * 60)

print(

    "Comparaciones de redes validadas:",

    redes_ok

)

print(

    "Clasificacion de coasignacion concordante:",

    coasignacion_ok

)

print(

    "Probabilidades de coasignacion concordantes:",

    probabilidades_ok

)

print(

    "Comparaciones topologicas:",

    len(validacion)

)

print(

    "Pares de enfermedades:",

    len(pares)

)

print(

    "Archivos generados:",

    6

)

print(

    "Tiempo:",

    round(perf_counter() - inicio, 2),

    "segundos"

)

if coasignacion_ok:

    print(

        "\nREDES Y CLASIFICACION DE COASIGNACION VALIDADAS"

    )

else:

    print(

        "\nREDES VALIDADAS; DIFERENCIAS DE COASIGNACION DOCUMENTADAS"

    )
