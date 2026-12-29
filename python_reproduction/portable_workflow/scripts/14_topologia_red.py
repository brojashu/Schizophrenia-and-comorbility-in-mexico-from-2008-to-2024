from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
from pathlib import Path
import time
import pandas as pd
import numpy as np
import igraph as ig

# ============================================================
# 14. TOPOLOGIA DE REDES DE MULTIMORBILIDAD FISICA
# ============================================================

inicio = time.time()

root = F20_ROOT
destino = F20_OUTPUT

carpeta_r = root / "sensibilidad de redes en R"

# 1. Recuperacion de nodos y enlaces

frecuencias = pd.read_csv(
    destino / "F20_frecuencias_red_python.csv"
)

frecuencias = frecuencias.loc[
    frecuencias["frecuencia"].gt(0)
].copy()

nombres = frecuencias["enfermedad"].tolist()

enlaces_32 = pd.read_csv(
    destino / "F20_enlaces_32_python.csv"
)

enlaces_34 = pd.read_csv(
    destino / "F20_enlaces_34_python.csv"
)

umbrales = [3, 5, 10]

print("=" * 60)
print("TOPOLOGIA DE REDES")
print("=" * 60)

print("igraph:", ig.__version__)

# 2. Funcion de seleccion de aristas

def seleccionar_aristas(enlaces, umbral):

    return enlaces.loc[
        enlaces["coocurrencias"].ge(umbral)
        & enlaces["q_value"].lt(0.05)
        & enlaces["lift"].gt(1)
    ].copy()

# 3. Comparacion de aristas entre universos

print("\nCONCORDANCIA ENTRE UNIVERSOS DE 34 Y 32 NODOS")

for umbral in umbrales:

    a = seleccionar_aristas(
        enlaces_34,
        umbral
    )

    b = seleccionar_aristas(
        enlaces_32,
        umbral
    )

    pares_a = {
        tuple(sorted(par))
        for par in a[
            ["enfermedad1", "enfermedad2"]
        ].itertuples(index=False, name=None)
    }

    pares_b = {
        tuple(sorted(par))
        for par in b[
            ["enfermedad1", "enfermedad2"]
        ].itertuples(index=False, name=None)
    }

    print(
        "Umbral:", umbral,
        "| Aristas discordantes:",
        len(pares_a.symmetric_difference(pares_b))
    )

# 4. Construccion de la red

def construir_red(enlaces, nombres, umbral):

    seleccion = seleccionar_aristas(
        enlaces,
        umbral
    )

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

# 5. Calculo de la topologia

resultados = []

centralidades = []

for umbral in umbrales:

    red = construir_red(
        enlaces_32,
        nombres,
        umbral
    )

    grados = np.asarray(
        red.degree()
    )

    indices_activos = np.flatnonzero(
        grados > 0
    ).tolist()

    red_activa = red.induced_subgraph(
        indices_activos
    )

    resultados.append({
        "threshold": umbral,

        "total_nodes": red.vcount(),

        "active_nodes": red_activa.vcount(),

        "isolated_nodes": int(
            (grados == 0).sum()
        ),

        "edges": red.ecount(),

        "components": len(
            red.connected_components()
        ),

        "active_components": len(
            red_activa.connected_components()
        ),

        "density_full": red.density(),

        "density_active": red_activa.density(),

        "mean_degree_full": np.mean(
            red.degree()
        ),

        "mean_degree_active": np.mean(
            red_activa.degree()
        ),

        "transitivity_global": (
            red.transitivity_undirected()
        ),

        "total_edge_weight": sum(
            red.es["weight"]
        )
    })

    # Grado y fuerza de los nodos

    centralidad = pd.DataFrame({
        "threshold": umbral,
        "disease": red.vs["name"],
        "degree": red.degree(),
        "strength": red.strength(
            weights="weight"
        )
    })

    centralidades.append(
        centralidad
    )

topologia = pd.DataFrame(resultados)

centralidad = pd.concat(
    centralidades,
    ignore_index=True
)

print("\nTOPOLOGIA RECONSTRUIDA")
print("=" * 60)

print(
    topologia.round(8).to_string(index=False)
)

# 6. Validacion cruzada con R

referencia = pd.read_csv(
    carpeta_r
    / "F20_network_topology_sensitivity.csv"
)

comparacion = topologia.merge(
    referencia,
    on="threshold",
    how="inner",
    suffixes=("_python", "_r"),
    validate="one_to_one"
)

print("\nVALIDACION TOPOLOGICA PYTHON-R")
print("=" * 60)

total_discordancias = 0

for variable in topologia.columns:

    if variable == "threshold":

        continue

    concordancia = np.isclose(
        comparacion[variable + "_python"],
        comparacion[variable + "_r"],
        rtol=0,
        atol=1e-6,
        equal_nan=True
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
    "\nTotal de discordancias:",
    total_discordancias
)

if (
    total_discordancias > 0
    or len(comparacion) != len(topologia)
    or len(comparacion) != len(referencia)
):

    raise ValueError(
        "Discordancias topologicas pendientes"
    )

# 7. Centralidad preliminar de la red principal

print("\nCENTRALIDAD DE LA RED PRINCIPAL")
print("=" * 60)

print(
    centralidad.loc[
        centralidad["threshold"].eq(5)
    ].sort_values(
        "strength",
        ascending=False
    ).to_string(index=False)
)

# 8. Inspeccionar referencia original de centralidad

referencia_centralidad = pd.read_csv(
    carpeta_r
    / "F20_network_centrality_sensitivity.csv"
)

print("\nREFERENCIA ORIGINAL DE CENTRALIDAD")
print("=" * 60)

print(
    "Variables:",
    referencia_centralidad.columns.tolist()
)

print(
    referencia_centralidad.head(15)
    .to_string(index=False)
)

# 9. Exportacion de resultados

topologia.to_csv(
    destino / "F20_network_topology_sensitivity_python.csv",
    index=False
)

centralidad.to_csv(
    destino / "F20_centralidad_preliminar_python.csv",
    index=False
)

# 10. Finalizacion

print("\nTOPOLOGIA VALIDADA")
print("=" * 60)

print(f"Tiempo: {time.time() - inicio:.2f} segundos")
