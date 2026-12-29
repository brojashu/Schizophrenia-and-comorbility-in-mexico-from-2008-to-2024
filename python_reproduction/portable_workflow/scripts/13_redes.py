from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
from pathlib import Path
import time
import pandas as pd
import numpy as np
from scipy.stats import hypergeom

# ============================================================
# 13. MATRIZ DE COOCCURRENCIA Y ASOCIACIONES DIAGNOSTICAS
# ============================================================

inicio = time.time()

root = F20_ROOT
destino = F20_OUTPUT

# 1. Recuperar los indicadores del diccionario original

diccionario = pd.read_csv(
    destino / "F20_diccionario_mm_v2_python.csv",
    nrows=0
)

variables = [
    variable
    for variable in diccionario.columns
    if variable.startswith("mm_")
    and variable != "mm_por_egreso"
]

if len(variables) != 34:

    raise ValueError(
        "Numero inesperado de indicadores fisicos"
    )

# 2. Recuperar poblacion elegible

base = pd.read_csv(
    destino / "F20_seleccion_analitica_python.csv",
    usecols=["id_insp", "elegible"] + variables,
    dtype={"id_insp": "string"}
)

base = base.loc[
    base["elegible"].eq(1)
].copy()

if not base[variables].isin([0, 1]).all().all():

    raise ValueError(
        "La matriz contiene valores no binarios"
    )

# 3. Construccion de la matriz binaria

# int64 evita desbordamientos en la multiplicacion matricial

X = base[variables].to_numpy(dtype=np.int64)

N = X.shape[0]

frecuencias = X.sum(axis=0)

coocurrencia = X.T @ X

if not np.array_equal(
    np.diag(coocurrencia),
    frecuencias
):

    raise ValueError(
        "Discordancia entre diagonal y frecuencias"
    )

print("=" * 60)
print("MATRIZ ORIGINAL DE ENFERMEDADES")
print("=" * 60)

print("Egresos:", N)
print("Enfermedades:", X.shape[1])

print(
    "Enfermedades con frecuencia positiva:",
    int((frecuencias > 0).sum())
)

print("\nENFERMEDADES SIN REGISTROS")

for nombre, frecuencia in zip(
    variables,
    frecuencias
):

    if frecuencia == 0:

        print(nombre)

# 4. Exportacion de matriz y frecuencias

pd.DataFrame(
    coocurrencia,
    index=variables,
    columns=variables
).to_csv(
    destino / "F20_coocurrencia_python.csv"
)

pd.DataFrame({
    "enfermedad": variables,
    "frecuencia": frecuencias,
    "prevalencia": 100 * frecuencias / N
}).to_csv(
    destino / "F20_frecuencias_red_python.csv",
    index=False
)

# 5. Correccion de Benjamini-Hochberg

def ajustar_bh(p_values):

    p = np.asarray(
        p_values,
        dtype=float
    )

    m = len(p)

    orden = np.argsort(
        p,
        kind="stable"
    )

    p_ordenados = p[orden]

    ajustados = (
        p_ordenados
        * m
        / np.arange(1, m + 1)
    )

    ajustados = np.minimum.accumulate(
        ajustados[::-1]
    )[::-1]

    resultado = np.empty(m)

    resultado[orden] = np.minimum(
        ajustados,
        1.0
    )

    return resultado

# 6. Jaccard, lift y prueba hipergeometrica

def construir_enlaces(matriz, nombres):

    n = matriz.shape[0]

    frecuencia = matriz.sum(axis=0)

    C = matriz.T @ matriz

    registros = []

    # Orden de triangulo superior equivalente a R

    for j in range(1, len(nombres)):

        for i in range(j):

            a = int(frecuencia[i])
            b = int(frecuencia[j])

            c = int(C[i, j])

            union = a + b - c

            jaccard = (
                c / union
                if union > 0
                else np.nan
            )

            lift = (
                n * c / (a * b)
                if a * b > 0
                else np.nan
            )

            esperados = a * b / n

            p_value = (
                float(
                    hypergeom.sf(
                        c - 1,
                        n,
                        a,
                        b
                    )
                )
                if c > 0
                else 1.0
            )

            registros.append({
                "enfermedad1": nombres[i],
                "enfermedad2": nombres[j],
                "coocurrencias": c,
                "jaccard": jaccard,
                "lift": lift,
                "n1": a,
                "n2": b,
                "esperados": esperados,
                "p_value": p_value
            })

    enlaces = pd.DataFrame(registros)

    enlaces = enlaces.sort_values(
        "coocurrencias",
        ascending=False,
        kind="stable"
    ).reset_index(drop=True)

    enlaces["q_value"] = ajustar_bh(
        enlaces["p_value"]
    )

    enlaces["significativo"] = (
        enlaces["q_value"] < 0.05
    )

    enlaces["enlace_principal"] = (
        enlaces["coocurrencias"].ge(5)
        & enlaces["q_value"].lt(0.05)
        & enlaces["lift"].gt(1)
    )

    return enlaces

# 7. Universo original de 34 enfermedades

enlaces_34 = construir_enlaces(
    X,
    variables
)

# 8. Universo de 32 enfermedades observadas

activas = frecuencias > 0

variables_32 = [
    nombre
    for nombre, activa in zip(
        variables,
        activas
    )
    if activa
]

X_32 = X[:, activas]

enlaces_32 = construir_enlaces(
    X_32,
    variables_32
)

# 9. Comparacion de umbrales originales

umbrales = [
    1, 3, 5, 10, 15, 20, 25, 30, 50
]

def evaluar_soporte(enlaces, nombres):

    registros = []

    for k in umbrales:

        seleccion = enlaces.loc[
            enlaces["coocurrencias"].ge(k)
            & enlaces["q_value"].lt(0.05)
            & enlaces["lift"].gt(1)
        ]

        nodos = set(
            seleccion["enfermedad1"]
        ).union(
            seleccion["enfermedad2"]
        )

        registros.append({
            "threshold": k,
            "total_nodes": len(nombres),
            "edges": len(seleccion),
            "active_nodes": len(nodos),
            "isolated_nodes": (
                len(nombres) - len(nodos)
            ),
            "total_edge_weight": (
                seleccion["jaccard"].sum()
            )
        })

    return pd.DataFrame(registros)

soporte_34 = evaluar_soporte(
    enlaces_34,
    variables
)

soporte_32 = evaluar_soporte(
    enlaces_32,
    variables_32
)

# 10. Resultados del universo de 34 enfermedades

print("\nUNIVERSO DE 34 ENFERMEDADES")
print("=" * 60)

print("Pares posibles:", len(enlaces_34))

print(
    "Pares observados:",
    int(
        enlaces_34["coocurrencias"].gt(0).sum()
    )
)

print(
    "Pares significativos:",
    int(
        enlaces_34["significativo"].sum()
    )
)

print(soporte_34.to_string(index=False))

# 11. Resultados del universo de 32 enfermedades

print("\nUNIVERSO DE 32 ENFERMEDADES")
print("=" * 60)

print("Pares posibles:", len(enlaces_32))

print(
    "Pares observados:",
    int(
        enlaces_32["coocurrencias"].gt(0).sum()
    )
)

print(
    "Pares significativos:",
    int(
        enlaces_32["significativo"].sum()
    )
)

print(soporte_32.to_string(index=False))

# 12. Validacion con resultados originales de R

archivo_r = (
    root / "sensibilidad de redes en R"
    / "F20_network_topology_sensitivity.csv"
)

referencia = pd.read_csv(archivo_r)

comparacion = soporte_32.merge(
    referencia,
    on="threshold",
    suffixes=("_python", "_r"),
    validate="one_to_one"
)

print("\nVALIDACION PRELIMINAR PYTHON-R")
print("=" * 60)

metricas = [
    "total_nodes",
    "active_nodes",
    "isolated_nodes",
    "edges",
    "total_edge_weight"
]

for variable in metricas:

    python = comparacion[variable + "_python"]
    r = comparacion[variable + "_r"]

    concordancia = np.isclose(
        python,
        r,
        rtol=0,
        atol=1e-6
    )

    print(
        variable,
        "| Discordancias:",
        int((~concordancia).sum())
    )

# 13. Exportacion

enlaces_34.to_csv(
    destino / "F20_enlaces_34_python.csv",
    index=False
)

enlaces_32.to_csv(
    destino / "F20_enlaces_32_python.csv",
    index=False
)

soporte_34.to_csv(
    destino / "F20_soporte_red_34_python.csv",
    index=False
)

soporte_32.to_csv(
    destino / "F20_soporte_red_32_python.csv",
    index=False
)

# 14. Asociaciones principales

print("\n20 COOCCURRENCIAS MAS FRECUENTES")
print("=" * 60)

print(
    enlaces_32[
        [
            "enfermedad1",
            "enfermedad2",
            "coocurrencias",
            "jaccard",
            "lift",
            "p_value",
            "q_value"
        ]
    ].head(20).to_string(index=False)
)

print("\nPROCESAMIENTO FINALIZADO")
print(f"Tiempo: {time.time() - inicio:.2f} segundos")
