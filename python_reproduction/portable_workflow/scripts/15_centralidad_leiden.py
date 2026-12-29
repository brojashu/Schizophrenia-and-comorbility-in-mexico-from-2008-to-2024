from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
from pathlib import Path
from collections import Counter
from itertools import combinations
from math import comb

import random
import time
import pandas as pd
import numpy as np
import igraph as ig

# ============================================================
# 15. CENTRALIDAD Y DETECCION DE COMUNIDADES LEIDEN
# SAEH Mexico, 2008-2024
# Version corregida
# ============================================================

inicio = time.time()

# 1. Configuracion

root = F20_ROOT

destino = F20_OUTPUT

carpeta_r = root / "sensibilidad de redes en R"

SEMILLA = 20261223
N_EJECUCIONES = 100
N_ITERACIONES = 10
RESOLUCION = 1.0

umbrales = [3, 5, 10]

# 2. Recuperacion de nodos y enlaces

frecuencias = pd.read_csv(
    destino / "F20_frecuencias_red_python.csv"
)

frecuencias = frecuencias.loc[
    frecuencias["frecuencia"].gt(0)
].copy()

nombres = frecuencias["enfermedad"].tolist()

enlaces = pd.read_csv(
    destino / "F20_enlaces_32_python.csv"
)

# 3. Funcion para construir la red

def construir_red(umbral):

    seleccion = enlaces.loc[
        enlaces["coocurrencias"].ge(umbral)
        & enlaces["q_value"].lt(0.05)
        & enlaces["lift"].gt(1)
    ]

    indice = {
        nombre: i
        for i, nombre in enumerate(nombres)
    }

    aristas = [
        (
            indice[fila.enfermedad1],
            indice[fila.enfermedad2]
        )
        for fila in seleccion.itertuples()
    ]

    red = ig.Graph(
        n=len(nombres),
        edges=aristas,
        directed=False
    )

    red.vs["name"] = nombres

    red.es["weight"] = (
        seleccion["jaccard"].tolist()
    )

    red.es["distancia"] = [
        1 / peso
        for peso in red.es["weight"]
    ]

    return red


# 4. Calculo de centralidad

resultados_centralidad = []
redes_activas = {}

for umbral in umbrales:

    red = construir_red(umbral)

    n = red.vcount()

    grados = np.asarray(
        red.degree()
    )

    activos = np.flatnonzero(
        grados > 0
    ).tolist()

    red_activa = red.induced_subgraph(
        activos
    )

    redes_activas[umbral] = red_activa

    # Fuerza ponderada

    fuerza = red.strength(
        weights="weight"
    )

    # Intermediacion normalizada

    intermediacion = np.asarray(
        red.betweenness(
            directed=False,
            weights="distancia"
        )
    )

    intermediacion = (
        intermediacion
        / comb(n - 1, 2)
    )

    # Centralidad de vector propio mediante NumPy

    eigenvector = np.zeros(n)

    n_activos = red_activa.vcount()

    adyacencia = np.zeros(
        (n_activos, n_activos),
        dtype=float
    )

    for (i, j), peso in zip(
        red_activa.get_edgelist(),
        red_activa.es["weight"]
    ):

        adyacencia[i, j] = peso
        adyacencia[j, i] = peso

    autovalores, autovectores = np.linalg.eigh(
        adyacencia
    )

    valores = np.abs(
        autovectores[:, -1]
    )

    valores = valores / valores.max()

    eigenvector[activos] = valores

    # Consolidar centralidades del umbral

    resultados_centralidad.append(
        pd.DataFrame({
            "threshold": umbral,
            "disease": red.vs["name"],
            "degree": grados,
            "strength": fuerza,
            "betweenness": intermediacion,
            "eigenvector": eigenvector,
            "active": grados > 0
        })
    )

# Consolidacion fuera del ciclo

centralidad = pd.concat(
    resultados_centralidad,
    ignore_index=True
)

# 5. Validacion cruzada de centralidad

referencia = pd.read_csv(
    carpeta_r
    / "F20_network_centrality_sensitivity.csv"
)

comparacion = centralidad.merge(
    referencia,
    on=["threshold", "disease"],
    how="inner",
    suffixes=("_python", "_r"),
    validate="one_to_one"
)

print("=" * 60)
print("VALIDACION DE CENTRALIDAD PYTHON-R")
print("=" * 60)

print("Registros Python:", len(centralidad))
print("Registros R:", len(referencia))
print("Registros comparables:", len(comparacion))

total_discordancias = 0

for variable in [
    "degree",
    "strength",
    "betweenness",
    "eigenvector",
    "active"
]:

    concordancia = np.isclose(
        comparacion[variable + "_python"].astype(float),
        comparacion[variable + "_r"].astype(float),
        rtol=0,
        atol=1e-6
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

    if discordancias > 0:

        print(
            comparacion.loc[
                ~concordancia,
                [
                    "threshold",
                    "disease",
                    variable + "_python",
                    variable + "_r"
                ]
            ].head(10).to_string(index=False)
        )

print(
    "Total de discordancias:",
    total_discordancias
)

if (
    total_discordancias > 0
    or len(comparacion) != len(centralidad)
    or len(comparacion) != len(referencia)
):

    raise ValueError(
        "La centralidad requiere revision"
    )

centralidad.to_csv(
    destino
    / "F20_network_centrality_sensitivity_python.csv",
    index=False
)

# 6. Funciones para evaluar particiones

def ari(particion_a, particion_b):

    n = len(particion_a)

    if n != len(particion_b):

        raise ValueError(
            "Particiones de distinta longitud"
        )

    if n < 2:

        return 1.0

    tabla = Counter(
        zip(particion_a, particion_b)
    )

    filas = Counter(particion_a)
    columnas = Counter(particion_b)

    suma_celdas = sum(
        comb(v, 2)
        for v in tabla.values()
    )

    suma_filas = sum(
        comb(v, 2)
        for v in filas.values()
    )

    suma_columnas = sum(
        comb(v, 2)
        for v in columnas.values()
    )

    esperado = (
        suma_filas
        * suma_columnas
        / comb(n, 2)
    )

    maximo = (
        suma_filas
        + suma_columnas
    ) / 2

    denominador = maximo - esperado

    if denominador == 0:

        return 1.0

    return (
        suma_celdas - esperado
    ) / denominador


def canonicalizar(particion):

    equivalencias = {}
    resultado = []

    for etiqueta in particion:

        if etiqueta not in equivalencias:

            equivalencias[etiqueta] = (
                len(equivalencias) + 1
            )

        resultado.append(
            equivalencias[etiqueta]
        )

    return tuple(resultado)


def calcular_modularidad(red, particion):

    membresia = [
        int(etiqueta) - 1
        for etiqueta in canonicalizar(particion)
    ]

    return red.modularity(
        membresia,
        weights="weight"
    )


# 7. Lectura de referencias originales

referencia_comunidades = pd.read_csv(
    carpeta_r
    / "F20_network_communities_sensitivity.csv"
)

referencia_leiden = pd.read_csv(
    carpeta_r
    / "F20_leiden_threshold_sensitivity.csv"
)

# 8. Deteccion de comunidades mediante Leiden

resultados_leiden = []
membresias_finales = []

for umbral in umbrales:

    red = redes_activas[umbral]

    generador = random.Random(SEMILLA)

    ig.set_random_number_generator(
        generador
    )

    particiones = []
    modularidades = []

    print("\n" + "=" * 60)
    print("LEIDEN | UMBRAL:", umbral)
    print("=" * 60)

    print("Nodos activos:", red.vcount())
    print("Aristas:", red.ecount())

    for ejecucion in range(N_EJECUCIONES):

        resultado = red.community_leiden(
            objective_function="modularity",
            weights="weight",
            resolution=RESOLUCION,
            n_iterations=N_ITERACIONES
        )

        membresia = canonicalizar(
            resultado.membership
        )

        modularidad = calcular_modularidad(
            red,
            membresia
        )

        particiones.append(membresia)
        modularidades.append(modularidad)

    # 9. Seleccion de maxima modularidad

    mejor = int(
        np.argmax(modularidades)
    )

    membresia_final = particiones[mejor]

    frecuencias_particiones = Counter(
        particiones
    )

    numero_comunidades = [
        len(set(particion))
        for particion in particiones
    ]

    # 10. Estabilidad de particiones

    resultados_ari = np.asarray([
        ari(a, b)
        for a, b in combinations(
            particiones,
            2
        )
    ])

    # 11. Comparacion de membresia con R

    original = referencia_comunidades.loc[
        referencia_comunidades[
            "threshold"
        ].eq(umbral)
    ].set_index("disease")

    nodos = red.vs["name"]

    if original.index.duplicated().any():

        raise ValueError(
            "Nodos duplicados en la referencia R"
        )

    if set(original.index) != set(nodos):

        raise ValueError(
            "Los nodos de Leiden no coinciden con R"
        )

    comunidad_r = (
        original.reindex(nodos)["community"]
        .astype(int)
        .tolist()
    )

    ari_python_r = ari(
        membresia_final,
        comunidad_r
    )

    modularidad_r_recalculada = (
        calcular_modularidad(
            red,
            comunidad_r
        )
    )

    # 12. Consolidacion de indicadores Leiden

    resultados_leiden.append({

        "threshold": umbral,

        "modularity_max": max(modularidades),

        "modularity_min": min(modularidades),

        "modularity_mean": np.mean(modularidades),

        "communities_best": len(
            set(membresia_final)
        ),

        "communities_min": min(
            numero_comunidades
        ),

        "communities_max": max(
            numero_comunidades
        ),

        "distinct_partitions": len(
            frecuencias_particiones
        ),

        "most_frequent_partition_pct": (
            100
            * max(frecuencias_particiones.values())
            / N_EJECUCIONES
        ),

        "pairwise_ARI_mean": np.mean(
            resultados_ari
        ),

        "pairwise_ARI_median": np.median(
            resultados_ari
        ),

        "pairwise_ARI_min": min(
            resultados_ari
        ),

        "identical_partitions_pct": (
            100 * np.mean(
                np.isclose(
                    resultados_ari,
                    1,
                    atol=1e-10,
                    rtol=0
                )
            )
        ),

        "ARI_python_R": ari_python_r,

        "modularity_R_recalculated": (
            modularidad_r_recalculada
        )
    })

    for nodo, comunidad in zip(
        nodos,
        membresia_final
    ):

        membresias_finales.append({
            "threshold": umbral,
            "disease": nodo,
            "community": comunidad
        })

    # 13. Resultados de cada umbral

    print(
        "Modularidad maxima Python:",
        max(modularidades)
    )

    print(
        "Modularidad de particion R recalculada:",
        modularidad_r_recalculada
    )

    print(
        "Comunidades:",
        len(set(membresia_final))
    )

    print(
        "Particiones distintas:",
        len(frecuencias_particiones)
    )

    print(
        "ARI medio interno:",
        np.mean(resultados_ari)
    )

    print(
        "ARI Python-R:",
        ari_python_r
    )

    print("\nMEMBRESIA FINAL")

    for enfermedad, comunidad in zip(
        nodos,
        membresia_final
    ):

        print(enfermedad, comunidad)

    # 14. Matriz de coasignacion

    if umbral == 5:

        coasignacion = np.zeros(
            (len(nodos), len(nodos))
        )

        for particion in particiones:

            p = np.asarray(particion)

            coasignacion += (
                p[:, None] == p[None, :]
            )

        coasignacion /= N_EJECUCIONES

        pd.DataFrame(
            coasignacion,
            index=nodos,
            columns=nodos
        ).to_csv(
            destino
            / "F20_leiden_coasignacion_python.csv"
        )

# 15. Consolidacion final de Leiden

resultados = pd.DataFrame(
    resultados_leiden
)

comunidades = pd.DataFrame(
    membresias_finales
)

print("\nRESUMEN DE SENSIBILIDAD LEIDEN")
print("=" * 60)

print(
    resultados.round(8)
    .to_string(index=False)
)

# 16. Comparacion de modularidad con R

comparacion_leiden = resultados.merge(
    referencia_leiden,
    on="threshold",
    suffixes=("_python", "_r"),
    validate="one_to_one"
)

print("\nCOMPARACION DE MODULARIDAD")
print("=" * 60)

print(
    comparacion_leiden[
        [
            "threshold",
            "modularity_max_python",
            "modularity_max_r",
            "modularity_R_recalculated",
            "ARI_python_R"
        ]
    ].to_string(index=False)
)

# 17. Exportacion de resultados

resultados.to_csv(
    destino
    / "F20_leiden_threshold_sensitivity_python.csv",
    index=False
)

comunidades.to_csv(
    destino
    / "F20_network_communities_sensitivity_python.csv",
    index=False
)

# 18. Finalizacion

print("\n" + "=" * 60)
print("PROCESAMIENTO FINALIZADO")
print("=" * 60)

print(f"Tiempo: {time.time() - inicio:.2f} segundos")
