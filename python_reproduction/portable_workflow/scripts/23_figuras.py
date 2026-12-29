from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import igraph as ig

from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap, BoundaryNorm
from adjustText import adjust_text


# ============================================================
# 1. CONFIGURACION
# ============================================================

inicio = perf_counter()

root = F20_ROOT
datos_dir = F20_OUTPUT
originales = root / "Figures"

destino = datos_dir / "figuras_python"
destino.mkdir(exist_ok=True)

np.random.seed(20261223)

AZUL = "#0072B2"
GRIS = "#66717D"
MARINO = "#17365D"

colores = {
    1: "#0072B2",
    2: "#E69F00",
    3: "#009E73",
    4: "#CC79A7"
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "figure.facecolor": "white",
    "savefig.facecolor": "white"
})


def guardar(fig, nombre):

    for extension in ["svg", "pdf", "png"]:

        fig.savefig(
            destino / f"{nombre}.{extension}",
            dpi=300,
            bbox_inches="tight"
        )

    plt.close(fig)

    print("GENERADA:", nombre)


def leer(nombre, **kwargs):

    ruta = datos_dir / nombre

    if not ruta.is_file():
        raise FileNotFoundError(ruta)

    return pd.read_csv(ruta, **kwargs)


# ============================================================
# 2. FIGURA 1. DIAGRAMA DE FLUJO
# ============================================================

base = leer(
    "F20_seleccion_analitica_python.csv",
    usecols=[
        "seleccion",
        "elegible",
        "multimorb_fisica"
    ]
)

frecuencias = base["seleccion"].value_counts()

n_inicial = len(base)

exclusiones = [
    int(frecuencias.get(1, 0)),
    int(frecuencias.get(2, 0)),
    int(frecuencias.get(3, 0)),
    int(frecuencias.get(4, 0))
]

n_elegible = int(base["elegible"].sum())

n_mm = int(
    base.loc[
        base["elegible"] == 1,
        "multimorb_fisica"
    ].sum()
)

n_no_mm = n_elegible - n_mm

assert n_inicial == 94072
assert n_elegible == 91794
assert sum(exclusiones) == 2278
assert n_mm == 2090

etapas = [n_inicial]

for n in exclusiones:
    etapas.append(etapas[-1] - n)

assert etapas[-1] == n_elegible

fig, ax = plt.subplots(figsize=(8.5, 10.5))

ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis("off")


def caja(x, y, ancho, alto, texto,
         fondo="white", texto_color=MARINO,
         borde=MARINO):

    rect = Rectangle(
        (x - ancho / 2, y - alto / 2),
        ancho,
        alto,
        facecolor=fondo,
        edgecolor=borde,
        linewidth=1.1
    )

    ax.add_patch(rect)

    ax.text(
        x, y, texto,
        ha="center",
        va="center",
        color=texto_color,
        fontsize=9.5
    )


def flecha(x1, y1, x2, y2):

    ax.annotate(
        "",
        xy=(x2, y2),
        xytext=(x1, y1),
        arrowprops={
            "arrowstyle": "-|>",
            "color": GRIS,
            "lw": 1.1
        }
    )


ys = [0.93, 0.77, 0.61, 0.45, 0.29]

textos = [
    (
        "Hospitalizations with schizophrenia\n"
        "as a principal or secondary diagnosis\n"
        "SAEH-SSA, Mexico, 2008-2024\n"
        f"(n = {etapas[0]:,})"
    ),
    (
        "Hospitalizations with known age\n"
        f"(n = {etapas[1]:,})"
    ),
    (
        "Hospitalizations among adults\n"
        f"(n = {etapas[2]:,})"
    ),
    (
        "Adults aged 18-99 years\n"
        f"(n = {etapas[3]:,})"
    ),
    (
        "Final analytical sample\n"
        f"(n = {etapas[4]:,})\n"
        f"{100 * n_elegible / n_inicial:.2f}% "
        "of initial hospitalizations"
    )
]

motivos = [
    "Missing age",
    "Age <18 years",
    "Age >=100 years",
    "Unknown discharge outcome"
]

for i, y in enumerate(ys):

    destacado = i in [0, 4]

    caja(
        0.31, y, 0.57, 0.11,
        textos[i],
        MARINO if destacado else "white",
        "white" if destacado else MARINO
    )

for i in range(4):

    y_medio = (ys[i] + ys[i + 1]) / 2

    flecha(
        0.31, ys[i] - 0.055,
        0.31, ys[i + 1] + 0.055
    )

    flecha(
        0.31, y_medio,
        0.65, y_medio
    )

    caja(
        0.815, y_medio, 0.33, 0.065,
        f"{motivos[i]}\n(n = {exclusiones[i]:,})",
        "#F3F5F7"
    )

ax.plot(
    [0.31, 0.31],
    [0.235, 0.17],
    color=GRIS
)

ax.plot(
    [0.25, 0.75],
    [0.17, 0.17],
    color=GRIS
)

for x in [0.25, 0.75]:
    flecha(x, 0.17, x, 0.125)

caja(
    0.25, 0.065, 0.46, 0.12,
    "Without physical multimorbidity\n"
    "Fewer than two conditions\n"
    f"n = {n_no_mm:,} "
    f"({100 * n_no_mm / n_elegible:.2f}%)",
    "#EAF1F8"
)

caja(
    0.75, 0.065, 0.46, 0.12,
    "With physical multimorbidity\n"
    "Two or more conditions\n"
    f"n = {n_mm:,} "
    f"({100 * n_mm / n_elegible:.2f}%)",
    "#EAF1F8"
)

guardar(fig, "Figure_1_Flowchart_python")


# ============================================================
# 3. FIGURA 2. TENDENCIAS TEMPORALES
# ============================================================

anual = leer("F20_figura2_python.csv")

assert anual["anio"].tolist() == list(range(2008, 2025))

fig, ejes = plt.subplots(
    2, 1,
    figsize=(9, 7),
    sharex=True,
    sharey=True
)

for ax, prefijo, titulo in [

    (
        ejes[0],
        "mm",
        "A. Physical multimorbidity"
    ),

    (
        ejes[1],
        "mort",
        "B. In-hospital mortality"
    )

]:

    ax.plot(
        anual["anio"],
        anual[f"{prefijo}_cruda"],
        "--o",
        color="#666666",
        markersize=4,
        linewidth=1.2,
        label="Observed proportion"
    )

    ax.plot(
        anual["anio"],
        anual[f"{prefijo}_aj"],
        "-D",
        color=AZUL,
        markersize=4,
        linewidth=1.8,
        label="Adjusted probability"
    )

    ax.fill_between(
        anual["anio"],
        anual[f"{prefijo}_li"],
        anual[f"{prefijo}_ls"],
        alpha=0.16,
        color=AZUL,
        label="95% CI"
    )

    ax.axvline(
        2020,
        color="#999999",
        linestyle=":",
        linewidth=1
    )

    ax.set_title(
        titulo,
        loc="left",
        fontweight="bold"
    )

    ax.set_ylabel("Hospitalizations (%)")
    ax.set_ylim(0, 6)
    ax.set_yticks(range(7))
    ax.grid(axis="y", alpha=0.2)

ejes[1].set_xlabel("Year")

ejes[1].set_xticks(
    [2008, 2012, 2016, 2020, 2024]
)

ejes[1].legend(
    loc="upper center",
    bbox_to_anchor=(0.5, -0.22),
    ncol=3,
    frameon=False
)

fig.subplots_adjust(hspace=0.3, bottom=0.17)

guardar(fig, "Figure_2_Temporal_trends_python")


# ============================================================
# 4. RECONSTRUCCION DE LA RED PRINCIPAL
# ============================================================

enlaces = leer("F20_enlaces_32_python.csv")

enlaces = enlaces.loc[
    (enlaces["coocurrencias"] >= 5)
    & (enlaces["q_value"] < 0.05)
    & (enlaces["lift"] > 1)
].copy()

comunidades = leer(
    "F20_network_communities_sensitivity_python.csv"
)

comunidades = comunidades.loc[
    comunidades["threshold"] == 5
].copy()

centralidad = leer(
    "F20_network_centrality_sensitivity_python.csv"
)

centralidad = centralidad.loc[
    centralidad["threshold"] == 5
].copy()

prevalencia = leer(
    "F20_prevalencia_enfermedades_python.csv"
).rename(columns={
    "enfermedad": "disease",
    "egresos": "frequency"
})

nombres_nodos = sorted(
    set(enlaces["enfermedad1"])
    | set(enlaces["enfermedad2"])
)

nodos = pd.DataFrame({
    "disease": nombres_nodos
})

nodos = (
    nodos
    .merge(
        comunidades[["disease", "community"]],
        on="disease",
        validate="one_to_one"
    )
    .merge(
        centralidad[["disease", "strength"]],
        on="disease",
        validate="one_to_one"
    )
    .merge(
        prevalencia[["disease", "frequency"]],
        on="disease",
        validate="one_to_one"
    )
)

assert len(nodos) == 22
assert len(enlaces) == 55
assert nodos["community"].nunique() == 4

etiquetas = {
    "mm_hta": "Hypertension",
    "mm_dm": "Diabetes mellitus",
    "mm_obesidad": "Obesity",
    "mm_dislipidemia": "Dyslipidemia",
    "mm_erc": "Chronic kidney disease",
    "mm_ic": "Heart failure",
    "mm_isquemica": "Ischemic heart disease",
    "mm_fa": "Atrial fibrillation",
    "mm_ecv": "Cerebrovascular disease",
    "mm_epoc": "COPD",
    "mm_asma": "Asthma",
    "mm_epilepsia": "Epilepsy",
    "mm_parkinson": "Parkinson's disease",
    "mm_tiroides": "Thyroid disorders",
    "mm_hepatica": "Liver disease",
    "mm_vih": "HIV infection",
    "mm_neo_solido": "Solid malignancies",
    "mm_artritis_inflam": "Inflammatory arthritis",
    "mm_osteoartritis": "Osteoarthritis",
    "mm_anemia_cronica": "Chronic anemia",
    "mm_tuberculosis": "Tuberculosis",
    "mm_valvulopatia": "Valvular heart disease"
}

nodos["label"] = nodos["disease"].map(etiquetas)

assert nodos["label"].notna().all()

print("\nRED PRINCIPAL")
print("Nodos activos:", len(nodos))
print("Aristas:", len(enlaces))


# ============================================================
# 5. COORDENADAS DE LA RED
# ============================================================

archivo_coordenadas = (
    originales / "Figure_3_Network_coordinates.csv"
)

if archivo_coordenadas.is_file():

    coordenadas = pd.read_csv(archivo_coordenadas)

    nodos = nodos.merge(
        coordenadas[["disease", "x", "y"]],
        on="disease",
        how="left",
        validate="one_to_one"
    )

    assert nodos[["x", "y"]].notna().all().all()

    print("Coordenadas graficas originales recuperadas")

else:

    indice = {
        enfermedad: i
        for i, enfermedad in enumerate(nodos["disease"])
    }

    pares = [
        (
            indice[fila.enfermedad1],
            indice[fila.enfermedad2]
        )
        for fila in enlaces.itertuples()
    ]

    red = ig.Graph(
        n=len(nodos),
        edges=pares,
        directed=False
    )

    distancias = (
        1 / np.sqrt(enlaces["jaccard"].to_numpy())
    )

    angulos = np.linspace(
        0, 2 * np.pi, len(nodos),
        endpoint=False
    )

    inicial = np.column_stack([
        np.cos(angulos),
        np.sin(angulos)
    ])

    xy = np.array(
        red.layout_kamada_kawai(
            weights=distancias.tolist(),
            maxiter=10000,
            seed=inicial.tolist()
        ).coords
    )

    xy -= xy.mean(axis=0)
    xy /= np.abs(xy).max()

    nodos["x"] = xy[:, 0]
    nodos["y"] = xy[:, 1]

    print("Coordenadas Kamada-Kawai calculadas en Python")

nodos.to_csv(
    destino / "Figure_3_Network_coordinates_python.csv",
    index=False
)


# ============================================================
# 6. FIGURA 3. RED DE MULTIMORBILIDAD
# ============================================================

fig, ax = plt.subplots(figsize=(12, 10))

coordenadas = nodos.set_index("disease")

w_min = enlaces["jaccard"].min()
w_max = enlaces["jaccard"].max()


def ancho_arista(peso):

    if w_max == w_min:
        return 1.0

    return (
        0.30
        + 3.20 * (peso - w_min) / (w_max - w_min)
    )


for fila in enlaces.itertuples():

    a = coordenadas.loc[fila.enfermedad1]
    b = coordenadas.loc[fila.enfermedad2]

    ax.plot(
        [a["x"], b["x"]],
        [a["y"], b["y"]],
        color=GRIS,
        alpha=0.60,
        linewidth=ancho_arista(fila.jaccard),
        zorder=1
    )

factor_tamano = 1100 / nodos["frequency"].max()

ax.scatter(
    nodos["x"],
    nodos["y"],
    s=nodos["frequency"] * factor_tamano,
    c=nodos["community"].map(colores),
    edgecolors="#303030",
    linewidths=0.6,
    alpha=0.95,
    zorder=2
)

textos = []

for fila in nodos.itertuples():

    textos.append(
        ax.text(
            fila.x,
            fila.y,
            fila.label,
            fontsize=9,
            color="#17212B",
            zorder=3
        )
    )

ax.margins(0.3)
ax.set_aspect("equal")
ax.axis("off")

fig.subplots_adjust(bottom=0.23)

adjust_text(
    textos,
    x=nodos["x"].to_numpy(),
    y=nodos["y"].to_numpy(),
    ax=ax,
    expand=(1.3, 1.5),
    arrowprops={
        "arrowstyle": "-",
        "color": "#808080",
        "lw": 0.5
    }
)

leyenda_comunidades = [

    Patch(
        facecolor=color,
        label=f"Community {comunidad}"
    )

    for comunidad, color in colores.items()
]

fig.legend(
    handles=leyenda_comunidades,
    loc="lower center",
    bbox_to_anchor=(0.5, 0.12),
    ncol=4,
    title="Leiden community",
    frameon=False
)

leyenda_tamanos = [

    ax.scatter(
        [],
        [],
        s=n * factor_tamano,
        color="#AAAAAA",
        label=f"{n:,}"
    )

    for n in [100, 500, 1000, 2000]
]

fig.legend(
    handles=leyenda_tamanos,
    loc="lower center",
    bbox_to_anchor=(0.5, 0.045),
    ncol=4,
    title="Hospitalizations",
    frameon=False
)

leyenda_aristas = [

    Line2D(
        [0], [0],
        color=GRIS,
        linewidth=ancho_arista(w),
        label=f"{w:.2f}"
    )

    for w in [0.01, 0.05, 0.10, 0.20]
    if w_min <= w <= w_max
]

fig.legend(
    handles=leyenda_aristas,
    loc="lower center",
    bbox_to_anchor=(0.5, -0.025),
    ncol=4,
    title="Jaccard coefficient",
    frameon=False
)

guardar(fig, "Figure_3_Multimorbidity_network_python")


# ============================================================
# 7. FIGURA S1. COASIGNACION DE COMUNIDADES
# ============================================================

matriz = leer(
    "F20_leiden_coasignacion_python.csv",
    index_col=0
)

# Normalizar etiquetas si fueron exportadas en ingles.

inverso = {
    etiqueta: codigo
    for codigo, etiqueta in etiquetas.items()
}

matriz.index = [
    inverso.get(str(x), str(x))
    for x in matriz.index
]

matriz.columns = [
    inverso.get(str(x), str(x))
    for x in matriz.columns
]

orden = (
    nodos.sort_values(
        ["community", "strength"],
        ascending=[True, False]
    )["disease"].tolist()
)

matriz = matriz.loc[orden, orden].astype(float)

M = matriz.to_numpy()

assert M.shape == (22, 22)
assert np.allclose(M, M.T)
assert np.allclose(np.diag(M), 1)
assert np.all((M >= 0) & (M <= 1))

matriz.to_csv(
    destino / "Figure_S1_Coassignment_matrix_python.csv"
)

valores = np.unique(np.round(M, 10))

fig, ax = plt.subplots(figsize=(12, 11))

if len(valores) == 4:

    cmap = ListedColormap([
        "#F2F4F6",
        "#BDD7E7",
        "#4292C6",
        "#08306B"
    ])

    limites = np.concatenate([
        [-0.001],
        (valores[:-1] + valores[1:]) / 2,
        [1.001]
    ])

    norma = BoundaryNorm(
        limites,
        cmap.N
    )

    imagen = ax.imshow(
        M,
        cmap=cmap,
        norm=norma,
        aspect="equal"
    )

    barra = fig.colorbar(
        imagen,
        ax=ax,
        ticks=valores,
        fraction=0.035,
        pad=0.05
    )

else:

    imagen = ax.imshow(
        M,
        cmap="Blues",
        vmin=0,
        vmax=1
    )

    barra = fig.colorbar(
        imagen,
        ax=ax,
        fraction=0.035,
        pad=0.05
    )

barra.set_label("Co-assignment probability")

labels = [etiquetas[x] for x in orden]

ax.set_xticks(range(22), labels)
ax.set_yticks(range(22), labels)

plt.setp(
    ax.get_xticklabels(),
    rotation=90,
    fontsize=8
)

plt.setp(
    ax.get_yticklabels(),
    fontsize=8
)

membresia = (
    nodos.set_index("disease")
    .loc[orden, "community"]
    .to_numpy()
)

for i in range(1, 22):

    if membresia[i] != membresia[i - 1]:

        ax.axhline(
            i - 0.5,
            color="white",
            linewidth=2
        )

        ax.axvline(
            i - 0.5,
            color="white",
            linewidth=2
        )

for i, comunidad in enumerate(membresia):

    color = colores[int(comunidad)]

    ax.add_patch(
        Rectangle(
            (i - 0.5, -0.95),
            1, 0.35,
            facecolor=color,
            clip_on=False
        )
    )

    ax.add_patch(
        Rectangle(
            (-0.95, i - 0.5),
            0.35, 1,
            facecolor=color,
            clip_on=False
        )
    )

ax.legend(
    handles=leyenda_comunidades,
    loc="upper center",
    bbox_to_anchor=(0.5, 1.12),
    ncol=4,
    frameon=False
)

guardar(fig, "Figure_S1_Community_coassignment_python")

print(
    "Probabilidades de coasignacion observadas:",
    valores
)


# ============================================================
# 8. LOCALIZACION DE RESULTADOS DE MORTALIDAD
# ============================================================

# Se localizan por estructura de variables para evitar
# depender de un nombre de archivo no confirmado.

def localizar_tabla(requeridas, seleccionar, nombre):

    candidatos = []

    for ruta in sorted(datos_dir.glob("*.csv")):

        nombre_archivo = ruta.name.lower()

        if not any(
            texto in nombre_archivo
            for texto in [
                "mortalidad",
                "margenes",
                "contrastes",
                "coeficientes",
                "modelos"
            ]
        ):
            continue

        if any(
            texto in nombre_archivo
            for texto in [
                "sensibilidad",
                "sensitivity",
                "patron",
                "tendencia",
                "validacion"
            ]
        ):
            continue

        cabecera = pd.read_csv(ruta, nrows=0)

        if set(requeridas).issubset(cabecera.columns):

            tabla = pd.read_csv(ruta)

            resultado = seleccionar(tabla)

            if resultado is not None:
                candidatos.append((ruta, resultado))

    if not candidatos:

        raise FileNotFoundError(
            f"No se localizaron los datos para {nombre}"
        )

    ruta, resultado = candidatos[0]

    for otra_ruta, otra_tabla in candidatos[1:]:

        if not resultado.equals(otra_tabla):

            raise ValueError(
                f"Archivos ambiguos para {nombre}: "
                f"{ruta.name} y {otra_ruta.name}"
            )

    print(nombre, "|", ruta.name)

    return resultado


# Panel A: OR secuenciales.

def seleccionar_a(tabla):

    sub = tabla.copy()

    sub["modelo"] = (
        sub["modelo"].astype(str)
        .str.lower()
        .str.replace("mortalidad_", "", regex=False)
    )

    sub = sub.loc[
        sub["variable"].isin([
            "multimorb_fisica",
            "1.multimorb_fisica"
        ])
        & sub["modelo"].isin([
            "m0", "m1", "m2", "m3"
        ])
    ]

    if (
        len(sub) != 4
        or sub["modelo"].nunique() != 4
    ):
        return None

    return (
        sub.set_index("modelo")
        .loc[["m0", "m1", "m2", "m3"]]
        .reset_index()
        [["modelo", "OR",
          "IC95_inferior", "IC95_superior"]]
    )


panel_a = localizar_tabla(
    [
        "modelo", "variable", "OR",
        "IC95_inferior", "IC95_superior"
    ],
    seleccionar_a,
    "Panel A"
)


# Panel B: RR estandarizados.

def seleccionar_b(tabla):

    if len(tabla) != 3:
        return None

    if set(tabla["posicion_f20"]) != {1, 2, 3}:
        return None

    return tabla[
        [
            "posicion_f20",
            "RR",
            "RR_IC95_inferior",
            "RR_IC95_superior"
        ]
    ].sort_values("posicion_f20").reset_index(drop=True)


panel_b = localizar_tabla(
    [
        "posicion_f20",
        "RR",
        "RR_IC95_inferior",
        "RR_IC95_superior"
    ],
    seleccionar_b,
    "Panel B"
)


# Panel C: probabilidades de mortalidad.

def seleccionar_c(tabla):

    if len(tabla) != 6:
        return None

    if set(tabla["posicion_f20"]) != {1, 2, 3}:
        return None

    if set(tabla["multimorb_fisica"]) != {0, 1}:
        return None

    if tabla.duplicated(
        ["posicion_f20", "multimorb_fisica"]
    ).any():
        return None

    return tabla[
        [
            "posicion_f20",
            "multimorb_fisica",
            "probabilidad",
            "IC95_inferior",
            "IC95_superior"
        ]
    ].sort_values(
        ["posicion_f20", "multimorb_fisica"]
    ).reset_index(drop=True)


panel_c = localizar_tabla(
    [
        "posicion_f20",
        "multimorb_fisica",
        "probabilidad",
        "IC95_inferior",
        "IC95_superior"
    ],
    seleccionar_c,
    "Panel C"
)


# ============================================================
# 9. PREPARACION DE PANELES
# ============================================================

panel_a = panel_a.rename(columns={
    "OR": "estimacion",
    "IC95_inferior": "inferior",
    "IC95_superior": "superior"
})

panel_a["modelo"] = [
    "M0. Unadjusted",
    "M1. Demographic",
    "M2. Demographic and temporal",
    "M3. Diagnostic position"
]

panel_b = panel_b.rename(columns={
    "RR": "estimacion",
    "RR_IC95_inferior": "inferior",
    "RR_IC95_superior": "superior"
})

posiciones = {
    1: "Principal only",
    2: "Secondary only",
    3: "Both"
}

panel_b["posicion"] = (
    panel_b["posicion_f20"].map(posiciones)
)

panel_c = panel_c.rename(columns={
    "probabilidad": "estimacion",
    "IC95_inferior": "inferior",
    "IC95_superior": "superior"
})

panel_c[
    ["estimacion", "inferior", "superior"]
] *= 100

panel_c["posicion"] = (
    panel_c["posicion_f20"].map(posiciones)
)

panel_c["multimorbilidad"] = (
    panel_c["multimorb_fisica"].map({
        0: "Without multimorbidity",
        1: "With multimorbidity"
    })
)


# ============================================================
# 10. VALIDACION CONTRA PANELES ORIGINALES
# ============================================================

for letra, tabla, claves, tolerancia in [

    ("A", panel_a, ["modelo"], 0.00002),

    ("B", panel_b, ["posicion"], 0.00002),

    (
        "C", panel_c,
        ["posicion", "multimorbilidad"],
        0.0001
    )

]:

    archivo_ref = (
        originales / f"Figure_4_Panel_{letra}_data.csv"
    )

    if archivo_ref.is_file():

        ref = pd.read_csv(archivo_ref)

        comparacion = tabla.merge(
            ref,
            on=claves,
            suffixes=("_python", "_R"),
            validate="one_to_one"
        )

        assert len(comparacion) == len(tabla) == len(ref)

        for variable in [
            "estimacion", "inferior", "superior"
        ]:

            assert np.allclose(
                comparacion[f"{variable}_python"],
                comparacion[f"{variable}_R"],
                atol=tolerancia,
                rtol=0
            ), (
                f"Discordancia en panel {letra}: "
                f"{variable}"
            )

        print(
            f"Panel {letra}: equivalencia numerica validada"
        )

    else:

        print(
            f"Panel {letra}: referencia grafica no disponible"
        )

    tabla.to_csv(
        destino / f"Figure_4_Panel_{letra}_data_python.csv",
        index=False
    )


# ============================================================
# 11. FIGURA 4. MULTIMORBILIDAD Y MORTALIDAD
# ============================================================

fig, ejes = plt.subplots(
    3, 1,
    figsize=(11, 10)
)


def forest(ax, tabla, etiqueta, titulo, xlabel):

    y = np.arange(len(tabla))[::-1]

    estimacion = tabla["estimacion"].to_numpy()
    inferior = tabla["inferior"].to_numpy()
    superior = tabla["superior"].to_numpy()

    ax.errorbar(
        estimacion,
        y,
        xerr=np.array([
            estimacion - inferior,
            superior - estimacion
        ]),
        fmt="s",
        color=AZUL,
        capsize=3,
        markersize=5
    )

    ax.axvline(
        1,
        color="#777777",
        linestyle="--"
    )

    ax.set_yticks(
        y,
        tabla[etiqueta]
    )

    ax.set_xscale("log")
    ax.set_xlabel(xlabel)

    ax.set_title(
        titulo,
        loc="left",
        fontweight="bold"
    )

    ax.grid(axis="x", alpha=0.15)

    for i, fila in enumerate(tabla.itertuples()):

        ax.text(
            1.04,
            y[i],
            f"{fila.estimacion:.2f} "
            f"({fila.inferior:.2f}-{fila.superior:.2f})",
            transform=ax.get_yaxis_transform(),
            va="center",
            fontsize=9
        )


forest(
    ejes[0],
    panel_a,
    "modelo",
    "A. Sequentially adjusted odds ratios",
    "Odds ratio (log scale)"
)

forest(
    ejes[1],
    panel_b,
    "posicion",
    "B. Standardized risk ratios by diagnostic position",
    "Risk ratio (log scale)"
)

ax = ejes[2]

for i, grupo in enumerate([0, 1]):

    sub = panel_c.loc[
        panel_c["multimorb_fisica"] == grupo
    ]

    y = np.array([2, 1, 0]) + (
        0.12 if grupo == 0 else -0.12
    )

    estimacion = sub["estimacion"].to_numpy()

    ax.errorbar(
        estimacion,
        y,
        xerr=np.array([
            estimacion - sub["inferior"].to_numpy(),
            sub["superior"].to_numpy() - estimacion
        ]),
        fmt="o" if grupo == 0 else "s",
        color=AZUL if grupo == 0 else "#E69F00",
        capsize=3,
        label=(
            "Without multimorbidity"
            if grupo == 0
            else "With multimorbidity"
        )
    )

ax.set_yticks(
    [2, 1, 0],
    ["Principal only", "Secondary only", "Both"]
)

ax.set_xlabel("Adjusted mortality probability (%)")

ax.set_title(
    "C. Standardized mortality probabilities",
    loc="left",
    fontweight="bold"
)

ax.set_xlim(left=0)

ax.grid(axis="x", alpha=0.15)

ax.legend(
    loc="upper center",
    bbox_to_anchor=(0.5, -0.27),
    ncol=2,
    frameon=False
)

fig.subplots_adjust(
    left=0.32,
    right=0.74,
    bottom=0.12,
    hspace=0.6
)

guardar(fig, "Figure_4_Multimorbidity_mortality_python")


# ============================================================
# 12. INVENTARIO FINAL
# ============================================================

print("\n" + "=" * 60)
print("REPRODUCCION GRAFICA FINALIZADA")
print("=" * 60)

for extension in ["svg", "pdf", "png"]:

    archivos = sorted(
        destino.glob(f"*.{extension}")
    )

    print(
        extension.upper(),
        "|",
        len(archivos),
        "archivos"
    )

    for archivo in archivos:
        print(" ", archivo.name)

print("\nDirectorio:", destino)

print(
    "Tiempo:",
    round(perf_counter() - inicio, 2),
    "segundos"
)
