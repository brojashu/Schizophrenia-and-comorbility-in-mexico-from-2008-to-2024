from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
from pathlib import Path
import time

import pandas as pd
import numpy as np
import igraph as ig

# ============================================================
# 17. CONSTRUCCION DE PATRONES COMUNITARIOS
# SAEH Mexico, 2008-2024
# ============================================================

inicio = time.time()

root = F20_ROOT

destino = F20_OUTPUT

carpeta = (
    root / "patrones de multimorbilidad y mortalidad"
)

# 1. Recuperacion de indicadores fisicos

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
    raise ValueError("Numero incorrecto de indicadores")

# 2. Recuperacion de la poblacion elegible

base = pd.read_csv(
    destino / "F20_seleccion_analitica_python.csv",
    usecols=[
        "id_insp",
        "elegible",
        "defuncion_audit",
        "n_enfermedades_fisicas"
    ] + variables,
    dtype={"id_insp": "string"}
)

base = base.loc[
    base["elegible"].eq(1)
].copy()

base = base.reset_index(drop=True)

if base["id_insp"].duplicated().any():
    raise ValueError("Identificadores duplicados")

if not base[variables].isin([0, 1]).all().all():
    raise ValueError("Indicadores fisicos no binarios")

# 3. Recuperacion de la particion principal

comunidades = pd.read_csv(
    destino
    / "F20_network_communities_sensitivity_python.csv"
)

principal = comunidades.loc[
    comunidades["threshold"].eq(5)
].copy()

nodos = principal["disease"].tolist()

if len(nodos) != 22:
    raise ValueError("Numero inesperado de nodos activos")

if principal["disease"].duplicated().any():
    raise ValueError("Nodos duplicados")

membresia = principal.set_index(
    "disease"
)["community"]

if membresia.nunique() != 4:
    raise ValueError("Numero inesperado de comunidades")

print("=" * 60)
print("CONSTRUCCION DE PATRONES COMUNITARIOS")
print("=" * 60)

print("Egresos:", len(base))
print("Enfermedades:", len(variables))
print("Nodos activos:", len(nodos))
print("Comunidades:", membresia.nunique())

# 4. Recuperacion de la particion alternativa
# mediante matriz de coasignacion

resumen_leiden = pd.read_csv(
    destino
    / "F20_leiden_threshold_sensitivity_python.csv"
)

fila_leiden = resumen_leiden.loc[
    resumen_leiden["threshold"].eq(5)
].iloc[0]

if fila_leiden["distinct_partitions"] != 2:
    raise ValueError(
        "La reconstruccion alternativa requiere dos particiones"
    )

coasignacion_df = pd.read_csv(
    destino / "F20_leiden_coasignacion_python.csv",
    index_col=0
)

if (
    set(coasignacion_df.index) != set(nodos)
    or set(coasignacion_df.columns) != set(nodos)
):

    raise ValueError(
        "Nodos discordantes en matriz de coasignacion"
    )

coasignacion = coasignacion_df.loc[
    nodos,
    nodos
].to_numpy(dtype=float)

if not np.allclose(
    coasignacion,
    coasignacion.T
):
    raise ValueError("Matriz de coasignacion no simetrica")

m = membresia.reindex(nodos).to_numpy()

misma_principal = (
    m[:, None] == m[None, :]
)

# Las posiciones intermedias indican desacuerdo
# entre las dos particiones encontradas.

inestables = (
    ~np.isclose(coasignacion, 0)
    & ~np.isclose(coasignacion, 1)
)

if not inestables.any():
    raise ValueError("No existe particion alternativa")

misma_alternativa = np.where(
    inestables,
    ~misma_principal,
    misma_principal
)

# Verificacion de que la matriz representa una particion

etiquetas_alt = np.zeros(
    len(nodos),
    dtype=int
)

comunidad_actual = 0

for i in range(len(nodos)):

    if etiquetas_alt[i] == 0:

        comunidad_actual += 1

        etiquetas_alt[
            misma_alternativa[i]
        ] = comunidad_actual

reconstruida = (
    etiquetas_alt[:, None]
    == etiquetas_alt[None, :]
)

if not np.array_equal(
    reconstruida,
    misma_alternativa
):

    raise ValueError(
        "La particion alternativa no es consistente"
    )

# Verificar la mezcla de las dos particiones

proporciones_principal = np.where(
    misma_principal[inestables],
    coasignacion[inestables],
    1 - coasignacion[inestables]
)

proporcion_principal = (
    proporciones_principal.mean()
)

if not np.allclose(
    proporciones_principal,
    proporcion_principal
):

    raise ValueError(
        "Frecuencia inconsistente de particiones"
    )

coasignacion_reconstruida = (
    proporcion_principal * misma_principal
    + (1 - proporcion_principal) * misma_alternativa
)

if not np.allclose(
    coasignacion,
    coasignacion_reconstruida
):

    raise ValueError(
        "No se reproduce la matriz de coasignacion"
    )

membresia_alt = pd.Series(
    etiquetas_alt,
    index=nodos,
    name="community"
)

print("\nPARTICION ALTERNATIVA RECUPERADA")
print("=" * 60)

print(
    "Frecuencia de particion principal:",
    100 * proporcion_principal
)

print(
    "Frecuencia de particion alternativa:",
    100 * (1 - proporcion_principal)
)

print(
    "Comunidades alternativas:",
    membresia_alt.nunique()
)

# 5. Validacion de modularidad alternativa

enlaces = pd.read_csv(
    destino / "F20_enlaces_32_python.csv"
)

enlaces = enlaces.loc[
    enlaces["coocurrencias"].ge(5)
    & enlaces["q_value"].lt(0.05)
    & enlaces["lift"].gt(1)
]

indice = {
    nodo: i
    for i, nodo in enumerate(nodos)
}

aristas = [
    (
        indice[fila.enfermedad1],
        indice[fila.enfermedad2]
    )
    for fila in enlaces.itertuples()
]

red = ig.Graph(
    n=len(nodos),
    edges=aristas,
    directed=False
)

red.vs["name"] = nodos

red.es["weight"] = (
    enlaces["jaccard"].tolist()
)

modularidad_principal = red.modularity(
    (membresia.reindex(nodos).astype(int) - 1).tolist(),
    weights="weight"
)

modularidad_alt = red.modularity(
    (membresia_alt.reindex(nodos).astype(int) - 1).tolist(),
    weights="weight"
)

print("\nVALIDACION DE MODULARIDAD")
print("=" * 60)

print("Principal:", modularidad_principal)
print("Alternativa:", modularidad_alt)

print(
    "Minima modularidad original Python:",
    fila_leiden["modularity_min"]
)

if not np.isclose(
    modularidad_principal,
    fila_leiden["modularity_max"],
    rtol=0,
    atol=1e-10
):

    raise ValueError(
        "Modularidad principal discordante"
    )

if not np.isclose(
    modularidad_alt,
    fila_leiden["modularity_min"],
    rtol=0,
    atol=1e-10
):

    raise ValueError(
        "Modularidad alternativa discordante"
    )

# 6. Construccion de patrones por egreso

def construir_patrones(datos, membresia):

    cargas = {}

    for comunidad in sorted(membresia.unique()):

        enfermedades = membresia.index[
            membresia.eq(comunidad)
        ].tolist()

        cargas[f"C{comunidad}"] = (
            datos[enfermedades].sum(axis=1)
        )

    cargas = pd.DataFrame(cargas)

    enfermedades_comunitarias = set(
        membresia.index
    )

    enfermedades_aisladas = [
        variable
        for variable in variables
        if variable not in enfermedades_comunitarias
    ]

    carga_total = (
        datos[variables].sum(axis=1)
    )

    carga_comunitaria = cargas.sum(axis=1)

    carga_aislada = (
        datos[enfermedades_aisladas].sum(axis=1)
    )

    n_comunidades = (
        cargas.ge(1).sum(axis=1)
    )

    n_comunidades_mm = (
        cargas.ge(2).sum(axis=1)
    )

    # Auditoria de consistencia

    if not carga_total.eq(
        carga_comunitaria + carga_aislada
    ).all():

        raise ValueError("Discordancia de carga total")

    if not carga_total.eq(
        datos["n_enfermedades_fisicas"]
    ).all():

        raise ValueError(
            "Discordancia con el diccionario principal"
        )

    # Clasificacion exclusiva original de R

    condiciones = [

        # 0. Sin enfermedades fisicas

        carga_total.eq(0),

        # 1. Una enfermedad fisica

        carga_total.eq(1),

        # 2. Multimorbilidad intracomunitaria

        carga_total.ge(2)
        & n_comunidades.eq(1)
        & carga_aislada.eq(0),

        # 3. Multimorbilidad intercomunitaria

        carga_total.ge(2)
        & n_comunidades.ge(2)
        & n_comunidades_mm.eq(0)
        & carga_aislada.eq(0),

        # 4. Multimorbilidad comunitaria mixta

        carga_total.ge(2)
        & n_comunidades.ge(2)
        & n_comunidades_mm.ge(1)
        & carga_aislada.eq(0),

        # 5. Comunitaria con enfermedades aisladas

        carga_total.ge(2)
        & carga_comunitaria.ge(1)
        & carga_aislada.ge(1),

        # 6. Multimorbilidad exclusivamente aislada

        carga_total.ge(2)
        & carga_comunitaria.eq(0)
        & carga_aislada.ge(2)

    ]

    if not np.all(
        np.column_stack(condiciones).sum(axis=1) == 1
    ):

        raise ValueError(
            "Clasificacion no mutuamente excluyente"
        )

    patron = np.select(
        condiciones,
        [0, 1, 2, 3, 4, 5, 6],
        default=-1
    )

    resultados = pd.DataFrame({

        "id_insp": datos["id_insp"],

        "patron_mm": patron,

        "n_comunidades": n_comunidades,

        "n_comunidades_mm": n_comunidades_mm,

        "carga_comunitaria": carga_comunitaria,

        "carga_aislada": carga_aislada,

        "carga_total": carga_total

    })

    return resultados, cargas


# 7. Aplicacion de ambas particiones

patrones, cargas = construir_patrones(
    base,
    membresia
)

patrones_alt, cargas_alt = construir_patrones(
    base,
    membresia_alt
)

patrones_alt = patrones_alt.rename(
    columns={
        "patron_mm": "patron_mm_alt"
    }
)

# 8. Distribucion de patrones principales

print("\nPATRONES PRINCIPALES")
print("=" * 60)

print(
    patrones["patron_mm"]
    .value_counts()
    .sort_index()
    .to_string()
)

print("\nPATRONES ALTERNATIVOS")
print("=" * 60)

print(
    patrones_alt["patron_mm_alt"]
    .value_counts()
    .sort_index()
    .to_string()
)

# 9. Validacion cruzada de patrones

def validar_patrones(
    python,
    archivo_stata,
    variables
):

    stata = pd.read_stata(
        archivo_stata,
        convert_categoricals=False
    )

    stata["id_insp"] = (
        stata["id_insp"]
        .astype("string")
        .str.strip()
    )

    comparacion = python[
        ["id_insp"] + variables
    ].merge(
        stata[
            ["id_insp"] + variables
        ],
        on="id_insp",
        how="inner",
        suffixes=("_python", "_stata"),
        validate="one_to_one"
    )

    print("Egresos Python:", len(python))
    print("Egresos Stata/R:", len(stata))
    print("Egresos comparables:", len(comparacion))

    total_discordancias = 0

    for variable in variables:

        discordancias = int(
            comparacion[variable + "_python"]
            .ne(comparacion[variable + "_stata"])
            .sum()
        )

        total_discordancias += discordancias

        print(
            variable,
            "| Discordancias:",
            discordancias
        )

    print(
        "Total de comparaciones:",
        len(comparacion) * len(variables)
    )

    print(
        "Total de discordancias:",
        total_discordancias
    )

    return (
        total_discordancias == 0
        and len(comparacion) == len(python)
        and len(comparacion) == len(stata)
    )


print("\nVALIDACION DE PATRONES PRINCIPALES")
print("=" * 60)

principal_valido = validar_patrones(
    patrones,
    carpeta / "F20_patrones_leiden.dta",
    [
        "patron_mm",
        "n_comunidades",
        "n_comunidades_mm",
        "carga_comunitaria",
        "carga_aislada",
        "carga_total"
    ]
)

print("\nVALIDACION DE PATRONES ALTERNATIVOS")
print("=" * 60)

alternativo_valido = validar_patrones(
    patrones_alt,
    carpeta / "F20_patrones_leiden_alt.dta",
    ["patron_mm_alt"]
)

# 10. Concordancia entre particiones

comparacion_patrones = patrones.merge(
    patrones_alt[
        ["id_insp", "patron_mm_alt"]
    ],
    on="id_insp",
    validate="one_to_one"
)

print("\nCLASIFICACION PRINCIPAL VS ALTERNATIVA")
print("=" * 60)

print(
    pd.crosstab(
        comparacion_patrones["patron_mm"],
        comparacion_patrones["patron_mm_alt"],
        margins=True
    )
)

multimorbidos = comparacion_patrones.loc[
    comparacion_patrones["carga_total"].ge(2)
]

acuerdo = (
    multimorbidos["patron_mm"]
    .eq(multimorbidos["patron_mm_alt"])
    .mean()
)

print(
    f"Concordancia entre patrones multimorbidos: "
    f"{100 * acuerdo:.4f}%"
)

# 11. Mortalidad segun patron comunitario

mortalidad = base[
    ["id_insp", "defuncion_audit"]
].merge(
    comparacion_patrones,
    on="id_insp",
    validate="one_to_one"
)

for variable in [
    "patron_mm",
    "patron_mm_alt"
]:

    resumen = (
        mortalidad.groupby(variable)
        .agg(
            egresos=("id_insp", "size"),
            defunciones=("defuncion_audit", "sum")
        )
    )

    resumen["mortalidad_pct"] = (
        100
        * resumen["defunciones"]
        / resumen["egresos"]
    )

    print("\nMORTALIDAD:", variable)
    print("=" * 60)

    print(
        resumen.round(4).to_string()
    )

# 12. Factibilidad estadistica por comunidad

factibilidad = []

for comunidad in cargas.columns:

    carga = cargas[comunidad]

    condiciones = {
        "Al menos una enfermedad": carga.ge(1),
        "Una enfermedad": carga.eq(1),
        "Multimorbilidad intracomunitaria": carga.ge(2)
    }

    for nombre, seleccion in condiciones.items():

        n = int(seleccion.sum())

        defunciones = int(
            base.loc[
                seleccion,
                "defuncion_audit"
            ].sum()
        )

        factibilidad.append({
            "comunidad": comunidad,
            "grupo": nombre,
            "egresos": n,
            "defunciones": defunciones,
            "mortalidad_pct": (
                100 * defunciones / n
                if n > 0
                else np.nan
            )
        })

factibilidad = pd.DataFrame(factibilidad)

print("\nFACTIBILIDAD POR COMUNIDAD")
print("=" * 60)

print(
    factibilidad.round(4).to_string(index=False)
)

# 13. Verificacion final

if not principal_valido or not alternativo_valido:

    raise ValueError(
        "Existen patrones pendientes de validacion"
    )

# 14. Exportacion

patrones.to_csv(
    destino / "F20_patrones_leiden_python.csv",
    index=False
)

patrones_alt[[
    "id_insp",
    "patron_mm_alt"
]].to_csv(
    destino / "F20_patrones_leiden_alt_python.csv",
    index=False
)

membresia_alt.rename_axis(
    "disease"
).reset_index().to_csv(
    destino / "F20_membresia_alt_python.csv",
    index=False
)

factibilidad.to_csv(
    destino / "F20_factibilidad_comunidades_python.csv",
    index=False
)

print("\n" + "=" * 60)
print("PATRONES COMUNITARIOS VALIDADOS")
print("=" * 60)

print(f"Tiempo: {time.time() - inicio:.2f} segundos")
