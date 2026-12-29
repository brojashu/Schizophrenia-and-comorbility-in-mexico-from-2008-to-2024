from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
from pathlib import Path
from time import perf_counter
from importlib.metadata import version, PackageNotFoundError

import hashlib
import platform
import sys
import unicodedata

import numpy as np
import pandas as pd

from scipy.stats import spearmanr


# ============================================================
# 1. CONFIGURACION
# ============================================================

inicio = perf_counter()

scripts_dir = F20_SCRIPTS

root = F20_ROOT
destino = F20_OUTPUT
figuras = destino / "figuras_python"

auditoria = []


def registrar(bloque, indicador, observado, esperado, correcto):

    estado = "OK" if correcto else "ERROR"

    auditoria.append({
        "bloque": bloque,
        "indicador": indicador,
        "observado": str(observado),
        "esperado": str(esperado),
        "estado": estado
    })

    print(
        f"[{estado}] {indicador}: {observado}"
    )


def comprobar(bloque, indicador, observado, esperado):

    registrar(
        bloque,
        indicador,
        observado,
        esperado,
        observado == esperado
    )


def pendiente(bloque, indicador, detalle):

    auditoria.append({
        "bloque": bloque,
        "indicador": indicador,
        "observado": detalle,
        "esperado": "Evidencia verificable",
        "estado": "PENDIENTE"
    })

    print(f"[PENDIENTE] {indicador}: {detalle}")


def cargar(nombre, **kwargs):

    ruta = destino / nombre

    if not ruta.is_file():

        pendiente(
            "archivos",
            nombre,
            "Archivo no localizado"
        )

        return None

    return pd.read_csv(ruta, **kwargs)


def sha256(ruta):

    h = hashlib.sha256()

    with ruta.open("rb") as f:

        for bloque in iter(
            lambda: f.read(1024 * 1024),
            b""
        ):
            h.update(bloque)

    return h.hexdigest()


# ============================================================
# 2. FUENTES ORIGINALES
# ============================================================

print("=" * 60)
print("FUENTES ORIGINALES")
print("=" * 60)

fuentes = [

    root / "base_egresos2008_2024.csv",

    root
    / "Base_Saeh_afecciones_2008_2024"
    / "afecciones_2008_2024.csv",

    root
    / "construcción del diccionario"
    / "DIAGNOSTICOS_20240416.xlsx",

    root
    / "construcción del diccionario"
    / "F20_diccionario_mm_v2.dta",

    root
    / "Cooper_ADMISSION_2024"
    / "Cooper_2024.xlsx",

    root
    / "Cooper_ADMISSION_2024"
    / "Cooper_adaptado_v3.dta"
]

for archivo in fuentes:

    comprobar(
        "fuentes",
        archivo.name,
        archivo.is_file(),
        True
    )

    if archivo.is_file():

        print(
            "  Tamaño (MB):",
            round(archivo.stat().st_size / 1024**2, 2)
        )


# ============================================================
# 3. INVENTARIO DE SCRIPTS
# ============================================================

print("\n" + "=" * 60)
print("INVENTARIO DE SCRIPTS PYTHON")
print("=" * 60)

nombres_scripts = [

    "00_verificar_entorno.py",
    "01_inspección_fuentes.py",
    "02_extraccion_afecciones_F20.py",
    "03_extraccion_egresos_F20.py",
    "04_integracion_longitudinal.py",
    "05_diagnosticos_unicos.py",
    "06_catalogo_codigos.py",
    "07_catalogo_DGIS.py",
    "08_diccionario_multimorbilidad.py",
    "09adaptacion_ADMISSION.py",
    "10sensibilidad_ADMISSION.py",
    "11_eligibilidad.py",
    "12_auditoria_temporal.py",
    "13_redes.py",
    "14_topologia_red.py",
    "15_centralidad_leiden.py",
    "16_mortalidad.py",
    "17_patrones.py",
    "18_mortalidad_patrones.py",
    "19_sensibilidad_mortalidad.py",
    "20_comparaciones_redes.py",
    "21_descriptivos_tendencias.py",
    "22_tablas_manuscrito.py",
    "23_figuras.py",
    "24_auditoria_integral.py"
]

archivos_locales = {
    unicodedata.normalize("NFC", p.name): p
    for p in scripts_dir.glob("*.py")
}

scripts = []

for nombre in nombres_scripts:

    ruta = archivos_locales.get(
        unicodedata.normalize("NFC", nombre)
    )

    comprobar(
        "scripts",
        nombre,
        ruta is not None,
        True
    )

    if ruta is not None:
        scripts.append(ruta)


# ============================================================
# 4. DIMENSIONES DE BASES DERIVADAS
# ============================================================

print("\n" + "=" * 60)
print("DIMENSIONES DE BASES DERIVADAS")
print("=" * 60)

dimensiones = {

    "F20_Afecciones_python.csv": 16941,

    "F20_Egresos_python.csv": 94072,

    "F20_integrada_long_python.csv": 166920,

    "F20_diagnosticos_unicos_python.csv": 159221,

    "F20_catalogo_codigos_python.csv": 2802,

    "CIE10_DGIS_2024_python.csv": 14498,

    "F20_catalogo_DGIS2024_python.csv": 2802,

    "F20_diccionario_mm_v2_python.csv": 2802,

    "F20_multimorbilidad_python.csv": 94072,

    "Cooper_mapeo_v3_python.csv": 1613,

    "Cooper_egresos_v3_python.csv": 94072,

    "Cooper_sensibilidad_v1_python.csv": 94072,

    "F20_seleccion_analitica_python.csv": 94072,

    "F20_auditoria_covariables_python.csv": 94072,

    "F20_network_centrality_sensitivity_python.csv": 96,

    "F20_prevalencia_enfermedades_python.csv": 34,

    "F20_tendencias_margenes_python.csv": 34,

    "F20_tendencias_coeficientes_python.csv": 42,

    "F20_figura2_python.csv": 17,

    "F20_tabla_entidades_python.csv": 32,

    "F20_mortalidad_estratos_python.csv": 9
}

for nombre, n_esperado in dimensiones.items():

    ruta = destino / nombre

    if not ruta.is_file():

        pendiente(
            "dimensiones",
            nombre,
            "No localizado"
        )

        continue

    primera_columna = pd.read_csv(
        ruta,
        nrows=0
    ).columns[0]

    n = len(
        pd.read_csv(
            ruta,
            usecols=[primera_columna]
        )
    )

    comprobar(
        "dimensiones",
        nombre,
        n,
        n_esperado
    )


# ============================================================
# 5. INTEGRIDAD DE IDENTIFICADORES
# ============================================================

# ============================================================
# 5. INTEGRIDAD DE IDENTIFICADORES
# ============================================================

print("\n" + "=" * 60)
print("INTEGRIDAD DE IDENTIFICADORES")
print("=" * 60)

egresos = cargar(
    "F20_Egresos_python.csv",
    usecols=["id_insp"],
    dtype={"id_insp": str}
)

dx = cargar(
    "F20_diagnosticos_unicos_python.csv",
    dtype=str
)

if egresos is not None and dx is not None:

    print("Variables de la base diagnostica:")
    print(dx.columns.tolist())

    if "codigo" not in dx.columns:

        candidatos = [
            v for v in dx.columns
            if v.lower() in [
                "diagnostico",
                "codigo_dx",
                "codigo_cie10",
                "diagnostico_cie10",
                "cie10",
                "afec",
                "dx",
                "codigo_diagnostico",
                "codigo_cie_10"
            ]
        ]

        if len(candidatos) != 1:

            raise ValueError(
                "No se pudo identificar de forma unica "
                "la variable diagnostica"
            )

        dx = dx.rename(
            columns={candidatos[0]: "codigo"}
        )

    dx = dx[["id_insp", "codigo"]]

    print("Variable diagnostica identificada correctamente")

    comprobar(
        "integridad",
        "Identificadores de egreso unicos",
        egresos["id_insp"].nunique(),
        94072
    )

    comprobar(
        "integridad",
        "Diagnosticos duplicados por egreso",
        int(dx.duplicated().sum()),
        0
    )

    comprobar(
        "integridad",
        "Codigos CIE-10 distintos",
        dx["codigo"].nunique(),
        2802
    )

    comprobar(
        "integridad",
        "Identificadores discordantes",
        len(
            set(egresos["id_insp"])
            ^ set(dx["id_insp"])
        ),
        0
    )

# ============================================================
# 6. POBLACION ANALITICA
# ============================================================

print("\n" + "=" * 60)
print("POBLACION ANALITICA")
print("=" * 60)

base = cargar(
    "F20_seleccion_analitica_python.csv",
    low_memory=False,
    dtype={"id_insp": str, "clues": str}
)

if base is not None:

    elegibles = base.loc[
        base["elegible"] == 1
    ].copy()

    comprobar(
        "poblacion",
        "Egresos elegibles",
        len(elegibles),
        91794
    )

    comprobar(
        "poblacion",
        "Egresos excluidos",
        len(base) - len(elegibles),
        2278
    )

    comprobar(
        "poblacion",
        "Defunciones",
        int(elegibles["defuncion_audit"].sum()),
        1145
    )

    comprobar(
        "poblacion",
        "Multimorbilidad",
        int(elegibles["multimorb_fisica"].sum()),
        2090
    )

    comprobar(
        "poblacion",
        "Establecimientos",
        elegibles["clues"].nunique(),
        1013
    )

    comprobar(
        "poblacion",
        "Muestra comun",
        int(elegibles["sexo_n"].isin([1, 2]).sum()),
        91788
    )

    carga = elegibles["carga_mm"].value_counts()

    for categoria, esperado in {
        0: 83681,
        1: 6023,
        2: 2090
    }.items():

        comprobar(
            "poblacion",
            f"Carga fisica {categoria}",
            int(carga.get(categoria, 0)),
            esperado
        )

    for categoria, esperado in {
        0: 91794,
        1: 88,
        2: 2105,
        3: 41,
        4: 44
    }.items():

        comprobar(
            "elegibilidad",
            f"Criterio de seleccion {categoria}",
            int((base["seleccion"] == categoria).sum()),
            esperado
        )


# ============================================================
# 7. DEFINICIONES ALTERNATIVAS ADMISSION
# ============================================================

print("\n" + "=" * 60)
print("ADMISSION")
print("=" * 60)

cooper = cargar(
    "Cooper_sensibilidad_v1_python.csv"
)

if cooper is not None:

    esperados = {
        "mm_cooper": 2026,
        "mm_sin_d649": 1879,
        "mm_ampliado": 2504,
        "mm_restringido": 2357
    }

    for variable, esperado in esperados.items():

        comprobar(
            "ADMISSION",
            variable,
            int(cooper[variable].sum()),
            esperado
        )


# ============================================================
# 8. REDES DE MULTIMORBILIDAD
# ============================================================

print("\n" + "=" * 60)
print("ANALISIS DE REDES")
print("=" * 60)

enlaces = cargar("F20_enlaces_32_python.csv")

if enlaces is not None:

    for umbral, n_aristas, n_nodos in [
        (3, 62, 23),
        (5, 55, 22),
        (10, 40, 16)
    ]:

        sub = enlaces.loc[
            (enlaces["coocurrencias"] >= umbral)
            & (enlaces["q_value"] < 0.05)
            & (enlaces["lift"] > 1)
        ]

        nodos = (
            set(sub["enfermedad1"])
            | set(sub["enfermedad2"])
        )

        comprobar(
            "redes",
            f"Aristas, umbral {umbral}",
            len(sub),
            n_aristas
        )

        comprobar(
            "redes",
            f"Nodos activos, umbral {umbral}",
            len(nodos),
            n_nodos
        )


# ============================================================
# 9. ESTABILIDAD COMUNITARIA
# ============================================================

print("\n" + "=" * 60)
print("ESTABILIDAD COMUNITARIA")
print("=" * 60)

matriz = cargar(
    "F20_leiden_coasignacion_python.csv",
    index_col=0
)

if matriz is not None:

    matriz = matriz.loc[
        matriz.index,
        matriz.index
    ].astype(float)

    M = matriz.to_numpy()

    comprobar(
        "Leiden",
        "Dimension de matriz",
        M.shape,
        (22, 22)
    )

    comprobar(
        "Leiden",
        "Simetria",
        bool(np.allclose(M, M.T)),
        True
    )

    comprobar(
        "Leiden",
        "Diagonal unitaria",
        bool(np.allclose(np.diag(M), 1)),
        True
    )

    i, j = np.triu_indices(22, k=1)

    pares = M[i, j]

    comprobar(
        "Leiden",
        "Pares evaluados",
        len(pares),
        231
    )

    separados = np.isclose(pares, 0)
    juntos = np.isclose(pares, 1)

    inestables = ~(separados | juntos)

    comprobar(
        "Leiden",
        "Siempre separados",
        int(separados.sum()),
        129
    )

    comprobar(
        "Leiden",
        "Siempre juntos",
        int(juntos.sum()),
        36
    )

    comprobar(
        "Leiden",
        "Pares inestables",
        int(inestables.sum()),
        66
    )

    archivo_r = (
        root / "Figures"
        / "Figure_S1_Coassignment_matrix.csv"
    )

    archivo_etiquetas = (
        root / "Figures"
        / "Figure_3_Network_coordinates.csv"
    )

    if (
        archivo_r.is_file()
        and archivo_etiquetas.is_file()
    ):

        etiquetas = pd.read_csv(
            archivo_etiquetas
        )

        inverso = dict(
            zip(
                etiquetas["label"],
                etiquetas["disease"]
            )
        )

        R = pd.read_csv(
            archivo_r,
            index_col=0
        )

        R.index = [
            inverso.get(x, x) for x in R.index
        ]

        R.columns = [
            inverso.get(x, x) for x in R.columns
        ]

        R = R.loc[
            matriz.index,
            matriz.columns
        ].to_numpy(dtype=float)

        pares_r = R[i, j]

        classes_python = np.where(
            separados,
            0,
            np.where(juntos, 2, 1)
        )

        classes_r = np.where(
            np.isclose(pares_r, 0),
            0,
            np.where(
                np.isclose(pares_r, 1),
                2,
                1
            )
        )

        comprobar(
            "Leiden",
            "Discordancias de clasificacion Python-R",
            int(
                (classes_python != classes_r).sum()
            ),
            0
        )

        diferencia = np.abs(pares - pares_r)

        registrar(
            "Leiden",
            "Diferencia absoluta maxima",
            float(diferencia.max()),
            "<= 0.02",
            diferencia.max() <= 0.020000001
        )

        rho = spearmanr(
            pares,
            pares_r
        ).statistic

        registrar(
            "Leiden",
            "Correlacion de Spearman",
            float(rho),
            1.0,
            bool(np.isclose(rho, 1))
        )

        print(
            "Diferencia absoluta media:",
            diferencia.mean()
        )

        print(
            "Concordancia numerica (%):",
            100 * np.isclose(
                pares,
                pares_r,
                atol=1e-8,
                rtol=0
            ).mean()
        )

        print(
            "NOTA: la concordancia numerica absoluta "
            "no es un requisito de equivalencia "
            "algoritmica entre estas realizaciones."
        )

    else:

        pendiente(
            "Leiden",
            "Comparacion de matrices Python-R",
            "Referencia grafica no disponible"
        )


# ============================================================
# 10. MODELOS PRINCIPALES DE MORTALIDAD
# ============================================================

print("\n" + "=" * 60)
print("MODELOS PRINCIPALES")
print("=" * 60)

modelos = cargar(
    "F20_mortalidad_modelos_python.csv"
)

referencia_or = {

    "m0_total": 6.446545,
    "m0": 6.446109,
    "m1": 2.436490,
    "m2": 2.108357,
    "m3": 0.854816,
    "m4_interaccion": 2.885192
}

if modelos is not None:

    modelos["modelo"] = (
        modelos["modelo"]
        .astype(str)
        .str.replace("mortalidad_", "", regex=False)
    )

    modelos = modelos.loc[
        modelos["variable"].isin([
            "multimorb_fisica",
            "1.multimorb_fisica"
        ])
    ]

    for nombre, esperado in referencia_or.items():

        sub = modelos.loc[
            modelos["modelo"] == nombre
        ]

        if len(sub) != 1:

            pendiente(
                "mortalidad",
                nombre,
                "Estimacion no identificada de forma unica"
            )

            continue

        observado = float(sub["OR"].iloc[0])

        registrar(
            "mortalidad",
            nombre,
            observado,
            esperado,
            bool(
                np.isclose(
                    observado,
                    esperado,
                    atol=0.00001,
                    rtol=0
                )
            )
        )

margenes = cargar(
    "F20_mortalidad_margins_python.csv"
)

if margenes is not None:

    comprobar(
        "mortalidad",
        "Probabilidades estandarizadas",
        len(margenes),
        6
    )

contrastes = cargar(
    "F20_mortalidad_contrastes_python.csv"
)

if contrastes is not None:

    comprobar(
        "mortalidad",
        "Contrastes por posicion",
        len(contrastes),
        3
    )


# ============================================================
# 11. LOCALIZACION DE VALIDACIONES EXPORTADAS
# ============================================================

print("\n" + "=" * 60)
print("VALIDACIONES DE MODELOS")
print("=" * 60)

cabeceras = {}

for ruta in destino.glob("*.csv"):

    try:

        cabeceras[ruta] = set(
            pd.read_csv(
                ruta,
                nrows=0
            ).columns
        )

    except Exception:

        pendiente(
            "inventario",
            ruta.name,
            "No fue posible leer la cabecera"
        )


def booleanos(serie):

    return (
        serie.astype(str)
        .str.strip()
        .str.lower()
        .isin(["true", "1", "1.0"])
    )


def validar_modelos(bloque, modelos_esperados,
                    columnas, filas_esperadas):

    requeridas = {"modelo"} | set(columnas)

    candidatos = []

    for ruta, campos in cabeceras.items():

        if not requeridas.issubset(campos):
            continue

        tabla = pd.read_csv(ruta)

        nombres = set(
            tabla["modelo"].astype(str)
        )

        if set(modelos_esperados) == nombres:

            candidatos.append((ruta, tabla))

    if not candidatos:

        pendiente(
            bloque,
            "Validacion de modelos",
            "CSV de validacion no localizado"
        )

        return

    for ruta, tabla in candidatos:

        print("Referencia:", ruta.name)

        comprobar(
            bloque,
            "Modelos distintos",
            tabla["modelo"].nunique(),
            len(modelos_esperados)
        )

        comprobar(
            bloque,
            "Filas de validacion",
            len(tabla),
            filas_esperadas
        )

        for variable in columnas:

            comprobar(
                bloque,
                variable + " discordancias",
                int((~booleanos(tabla[variable])).sum()),
                0
            )


validar_modelos(
    "modelos_principales",

    [
        "m0_total",
        "m0",
        "m1",
        "m2",
        "m3",
        "m4_interaccion"
    ],

    [
        "OR_concordante",
        "se_concordante",
        "loglik_concordante"
    ],

    6
)

validar_modelos(
    "modelos_patrones",

    [
        "a0", "a1", "a2", "a3",
        "b0", "b1", "b2", "b3",
        "alt_a3", "alt_b3"
    ],

    [
        "OR_concordante",
        "se_concordante",
        "loglik_concordante"
    ],

    15
)

validar_modelos(
    "modelos_sensibilidad",

    [
        "sens_referencia",
        "sens_cooper_m0",
        "sens_cooper_m1",
        "sens_cooper_m2",
        "sens_cooper_m3",
        "sens_cooper_m4",
        "sens_estancia_m2",
        "sens_estancia_m3",
        "sens_temporal_m2",
        "sens_temporal_m3",
        "sens_calidad_m3",
        "sens_f20_principal",
        "sens_f20_secundario",
        "sens_periodo_pre",
        "sens_periodo_post",
        "sens_periodo_interaccion"
    ],

    [
        "N_ok",
        "eventos_ok",
        "hospitales_ok",
        "loglik_ok",
        "OR_ok",
        "se_ok"
    ],

    16
)


# ============================================================
# 12. VALIDACIONES DESCRIPTIVAS Y ADMINISTRATIVAS
# ============================================================

print("\n" + "=" * 60)
print("VALIDACIONES COMPLEMENTARIAS")
print("=" * 60)

validacion21 = cargar(
    "F20_validacion_descriptivos_tendencias.csv"
)

if validacion21 is not None:

    comprobar(
        "descriptivos_tendencias",
        "Comparaciones",
        len(validacion21),
        389
    )

    comprobar(
        "descriptivos_tendencias",
        "Discordancias",
        int(
            (
                ~booleanos(
                    validacion21["concordante"]
                )
            ).sum()
        ),
        0
    )

validacion22 = cargar(
    "F20_validacion_administrativa_python.csv"
)

if validacion22 is not None:

    comprobar(
        "administrativa",
        "Variables",
        len(validacion22),
        21
    )

    comprobar(
        "administrativa",
        "Comparaciones individuales",
        int(validacion22["comparaciones"].sum()),
        1975512
    )

    comprobar(
        "administrativa",
        "Discordancias",
        int(validacion22["discordancias"].sum()),
        0
    )


# ============================================================
# 13. VERIFICACION DE FIGURAS
# ============================================================

print("\n" + "=" * 60)
print("FIGURAS CIENTIFICAS")
print("=" * 60)

nombres_figuras = [

    "Figure_1_Flowchart_python",

    "Figure_2_Temporal_trends_python",

    "Figure_3_Multimorbidity_network_python",

    "Figure_4_Multimorbidity_mortality_python",

    "Figure_S1_Community_coassignment_python"
]

for nombre in nombres_figuras:

    for extension in ["svg", "pdf", "png"]:

        ruta = figuras / f"{nombre}.{extension}"

        comprobar(
            "figuras",
            ruta.name,
            ruta.is_file()
            and ruta.stat().st_size > 0,
            True
        )


# ============================================================
# 14. ENTORNO COMPUTACIONAL
# ============================================================

print("\n" + "=" * 60)
print("ENTORNO COMPUTACIONAL")
print("=" * 60)

software = [
    {
        "componente": "Python",
        "version": platform.python_version()
    },
    {
        "componente": "Sistema operativo",
        "version": platform.platform()
    },
    {
        "componente": "Arquitectura",
        "version": platform.machine()
    }
]

bibliotecas = [

    "pandas",
    "numpy",
    "scipy",
    "statsmodels",
    "igraph",
    "scikit-learn",
    "openpyxl",
    "matplotlib",
    "adjustText"
]

for biblioteca in bibliotecas:

    try:
        instalada = version(biblioteca)

    except PackageNotFoundError:
        instalada = "No instalada"

    software.append({
        "componente": biblioteca,
        "version": instalada
    })

software = pd.DataFrame(software)

print(software.to_string(index=False))

software.to_csv(
    destino / "F20_software_python.csv",
    index=False
)


# ============================================================
# 15. MANIFIESTO SHA-256
# ============================================================

print("\n" + "=" * 60)
print("GENERACION DE MANIFIESTO")
print("=" * 60)

manifiesto = []


def inventariar(ruta, categoria, calcular_hash=True):

    if not ruta.is_file():
        return

    if categoria == "script":

        ruta_relativa = str(
            ruta.relative_to(scripts_dir)
        )

    else:

        ruta_relativa = str(
            ruta.relative_to(root)
        )

    manifiesto.append({
        "categoria": categoria,
        "ruta_relativa": ruta_relativa,
        "bytes": ruta.stat().st_size,
        "sha256": (
            sha256(ruta)
            if calcular_hash
            else "No calculado"
        )
    })


for ruta in fuentes:

    # No se releen los dos CSV nacionales de gran tamaño.

    inventariar(
        ruta,
        "fuente",
        calcular_hash=(
            ruta.is_file()
            and ruta.stat().st_size < 100 * 1024**2
        )
    )

for ruta in scripts:

    inventariar(
        ruta,
        "script"
    )

excluir = {
    "F20_manifiesto_reproducibilidad.csv",
    "F20_auditoria_integral_python.csv"
}

for ruta in sorted(destino.rglob("*")):

    if (
        ruta.is_file()
        and ruta.name not in excluir
        and not ruta.name.startswith(".")
    ):

        inventariar(
            ruta,
            "resultado"
        )

manifiesto = pd.DataFrame(manifiesto)

manifiesto.to_csv(
    destino / "F20_manifiesto_reproducibilidad.csv",
    index=False
)

print(
    "Archivos inventariados:",
    len(manifiesto)
)


# ============================================================
# 16. RESULTADO FINAL DE LA AUDITORIA
# ============================================================

auditoria = pd.DataFrame(auditoria)

auditoria.to_csv(
    destino / "F20_auditoria_integral_python.csv",
    index=False
)

print("\n" + "=" * 60)
print("AUDITORIA INTEGRAL")
print("=" * 60)

print(auditoria["estado"].value_counts())

errores = auditoria.loc[
    auditoria["estado"] == "ERROR"
]

pendientes = auditoria.loc[
    auditoria["estado"] == "PENDIENTE"
]

print("\nComprobaciones:", len(auditoria))
print("Errores:", len(errores))
print("Pendientes:", len(pendientes))

if not errores.empty:

    print("\nERRORES DETECTADOS")
    print(errores.to_string(index=False))

if not pendientes.empty:

    print("\nCOMPROBACIONES PENDIENTES")
    print(pendientes.to_string(index=False))

print(
    "\nTiempo:",
    round(perf_counter() - inicio, 2),
    "segundos"
)

if not errores.empty:

    raise RuntimeError(
        "La auditoria encontro errores"
    )

if not pendientes.empty:

    print(
        "AUDITORIA FINALIZADA CON COMPROBACIONES PENDIENTES"
    )

else:

    print(
        "AUDITORIA INTEGRAL FINALIZADA SIN ERRORES"
    )
