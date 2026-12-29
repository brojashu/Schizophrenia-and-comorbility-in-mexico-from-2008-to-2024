from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
from pathlib import Path
from time import perf_counter
from io import StringIO

import numpy as np
import pandas as pd
import statsmodels.api as sm

from scipy.special import expit
from scipy.stats import norm


# ============================================================
# 1. CONFIGURACION
# ============================================================

inicio = perf_counter()

root = F20_ROOT
destino = F20_OUTPUT

archivo = destino / "F20_seleccion_analitica_python.csv"

archivo_stata = (
    root
    / "epidemiología descriptiva y análisis de redes"
    / "F20_red_fisica_v1.dta"
)

for ruta in [archivo, archivo_stata]:
    if not ruta.is_file():
        raise FileNotFoundError(ruta)

comparaciones = []


def comparar(bloque, elemento, metrica, python, stata, tolerancia=0):

    diferencia = float(python) - float(stata)

    concordante = bool(
        np.isclose(
            python,
            stata,
            atol=tolerancia,
            rtol=0
        )
    )

    comparaciones.append({
        "bloque": bloque,
        "elemento": elemento,
        "metrica": metrica,
        "python": python,
        "stata": stata,
        "diferencia": diferencia,
        "concordante": concordante
    })


# ============================================================
# 2. POBLACION ANALITICA
# ============================================================

datos = pd.read_csv(
    archivo,
    dtype={"id_insp": str, "clues": str},
    low_memory=False
)

enfermedades = [
    "mm_hta",
    "mm_dm",
    "mm_obesidad",
    "mm_dislipidemia",
    "mm_erc",
    "mm_ic",
    "mm_isquemica",
    "mm_fa",
    "mm_ecv",
    "mm_epoc",
    "mm_asma",
    "mm_bronquiectasia",
    "mm_epilepsia",
    "mm_parkinson",
    "mm_esclerosis_multiple",
    "mm_fibrosis_quistica",
    "mm_tiroides",
    "mm_hepatica",
    "mm_eii",
    "mm_vih",
    "mm_addison",
    "mm_neo_solido",
    "mm_neo_hematologico",
    "mm_conectivo",
    "mm_artritis_inflam",
    "mm_osteoartritis",
    "mm_osteoporosis",
    "mm_gota",
    "mm_vascular_periferica",
    "mm_pancreatitis_cronica",
    "mm_anemia_cronica",
    "mm_tuberculosis",
    "mm_valvulopatia",
    "mm_endometriosis"
]

variables = [
    "id_insp",
    "elegible",
    "anio",
    "clues",
    "edad_anios",
    "sexo_n",
    "posicion_f20",
    "estancia_dias",
    "multimorb_fisica",
    "n_enfermedades_fisicas",
    "defuncion_audit"
] + enfermedades

faltantes = [
    v for v in variables
    if v not in datos.columns
]

if faltantes:
    raise ValueError(f"Variables faltantes: {faltantes}")

datos = datos.loc[datos["elegible"] == 1].copy()

if datos["id_insp"].isna().any():
    raise ValueError("Existen identificadores ausentes")

if not datos["id_insp"].is_unique:
    raise ValueError("Existen identificadores duplicados")

for v in variables:

    if v not in ["id_insp", "clues"]:

        datos[v] = pd.to_numeric(
            datos[v],
            errors="raise"
        )

if datos[enfermedades].isna().any().any():
    raise ValueError("Indicadores de enfermedad ausentes")

if not datos[enfermedades].isin([0, 1]).all().all():
    raise ValueError("Indicadores de enfermedad no binarios")

if not np.array_equal(
    datos[enfermedades].sum(axis=1).to_numpy(),
    datos["n_enfermedades_fisicas"].to_numpy()
):
    raise ValueError("Discordancia en numero de enfermedades")

if not np.array_equal(
    (datos["n_enfermedades_fisicas"] >= 2).astype(int),
    datos["multimorb_fisica"]
):
    raise ValueError("Discordancia en multimorbilidad")

N = len(datos)

print("=" * 60)
print("POBLACION ANALITICA")
print("=" * 60)

print("Egresos:", N)
print("Multimorbilidad:", datos["multimorb_fisica"].sum())
print("Defunciones:", datos["defuncion_audit"].sum())

comparar("poblacion", "total", "egresos", N, 91794)

comparar(
    "poblacion", "total", "multimorbilidad",
    datos["multimorb_fisica"].sum(), 2090
)

comparar(
    "poblacion", "total", "defunciones",
    datos["defuncion_audit"].sum(), 1145
)


# ============================================================
# 3. ESTADISTICA DESCRIPTIVA CONTINUA
# ============================================================

filas = []

for grupo in ["Total", 0, 1]:

    sub = (
        datos
        if grupo == "Total"
        else datos.loc[datos["multimorb_fisica"] == grupo]
    )

    for variable in ["edad_anios", "estancia_dias"]:

        x = sub[variable].dropna().to_numpy()

        q25, q50, q75 = np.quantile(
            x,
            [0.25, 0.50, 0.75],
            method="averaged_inverted_cdf"
        )

        filas.append({
            "multimorbilidad": str(grupo),
            "variable": variable,
            "n": len(x),
            "media": np.mean(x),
            "de": np.std(x, ddof=1),
            "min": np.min(x),
            "p25": q25,
            "mediana": q50,
            "p75": q75,
            "max": np.max(x)
        })

descriptivos = pd.DataFrame(filas)

print("\n" + "=" * 60)
print("EDAD Y ESTANCIA HOSPITALARIA")
print("=" * 60)

print(descriptivos.to_string(index=False))

# Referencias del tabstat original de Stata.

referencias_continuas = [
    ("0", "edad_anios",
     89704, 39.296, 13.6435, 18, 28, 38, 48, 99),

    ("0", "estancia_dias",
     89704, 73.92885, 750.8974, 0, 12, 20, 31, 24844),

    ("1", "edad_anios",
     2090, 53.31818, 15.42712, 18, 43, 54, 63, 94),

    ("1", "estancia_dias",
     2090, 198.478, 1629.873, 0, 4, 9, 22, 25560),

    ("Total", "edad_anios",
     91794, 39.61526, 13.84551, 18, 29, 38, 49, 99),

    ("Total", "estancia_dias",
     91794, 76.76464, 782.1826, 0, 12, 20, 31, 25560)
]

metricas = [
    "n", "media", "de", "min",
    "p25", "mediana", "p75", "max"
]

for grupo, variable, *valores in referencias_continuas:

    fila = descriptivos.loc[
        (descriptivos["multimorbilidad"] == grupo)
        & (descriptivos["variable"] == variable)
    ].iloc[0]

    for metrica, referencia in zip(metricas, valores):

        tolerancia = (
            0.0006 if metrica in ["media", "de"] else 0
        )

        comparar(
            "descriptivos",
            f"{variable}_{grupo}",
            metrica,
            fila[metrica],
            referencia,
            tolerancia
        )

descriptivos.to_csv(
    destino / "F20_descriptivos_continuos_python.csv",
    index=False
)


# ============================================================
# 4. ESTADISTICA DESCRIPTIVA CATEGORICA
# ============================================================

filas = []

categoricas = [
    "sexo_n",
    "posicion_f20",
    "defuncion_audit",
    "n_enfermedades_fisicas"
]

for variable in categoricas:

    tabla = pd.crosstab(
        datos[variable],
        datos["multimorb_fisica"]
    ).reindex(columns=[0, 1], fill_value=0)

    for categoria, fila in tabla.iterrows():

        n0 = int(fila[0])
        n1 = int(fila[1])

        filas.append({
            "variable": variable,
            "categoria": categoria,
            "sin_mm": n0,
            "con_mm": n1,
            "total": n0 + n1,
            "pct_sin_mm": 100 * n0 / 89704,
            "pct_con_mm": 100 * n1 / 2090
        })

categorias = pd.DataFrame(filas)

categorias.to_csv(
    destino / "F20_descriptivos_categoricos_python.csv",
    index=False
)

print("\n" + "=" * 60)
print("ESTADISTICA DESCRIPTIVA CATEGORICA")
print("=" * 60)

print(categorias.to_string(index=False))

referencias_categoricas = {
    "sexo_n": {
        1: (53639, 960),
        2: (36059, 1130),
        9: (6, 0)
    },
    "posicion_f20": {
        1: (74722, 844),
        2: (8856, 1214),
        3: (6126, 32)
    },
    "defuncion_audit": {
        0: (88701, 1948),
        1: (1003, 142)
    }
}

for variable, referencia in referencias_categoricas.items():

    tabla = pd.crosstab(
        datos[variable],
        datos["multimorb_fisica"]
    )

    for categoria, valores in referencia.items():

        for grupo, esperado in enumerate(valores):

            observado = (
                tabla.at[categoria, grupo]
                if categoria in tabla.index
                and grupo in tabla.columns
                else 0
            )

            comparar(
                "categoricas",
                f"{variable}_{categoria}",
                f"mm_{grupo}",
                observado,
                esperado
            )


# ============================================================
# 5. PREVALENCIA DE LAS 34 ENFERMEDADES
# ============================================================

frecuencias_stata = [
    2151, 2630, 1839, 325, 393, 222, 43,
    35, 37, 300, 59, 2, 1153, 70, 5, 3,
    637, 131, 10, 143, 0, 231, 38, 28,
    34, 21, 6, 5, 8, 0, 12, 130, 16, 1
]

prevalencia = pd.DataFrame({
    "enfermedad": enfermedades,
    "egresos": [
        int(datos[v].sum())
        for v in enfermedades
    ],
    "egresos_stata": frecuencias_stata
})

prevalencia["prevalencia_pct"] = (
    100 * prevalencia["egresos"] / N
)

for fila in prevalencia.itertuples():

    comparar(
        "prevalencia",
        fila.enfermedad,
        "frecuencia",
        fila.egresos,
        fila.egresos_stata
    )

prevalencia = prevalencia.sort_values(
    "egresos",
    ascending=False
)

print("\n" + "=" * 60)
print("PREVALENCIA DE ENFERMEDADES")
print("=" * 60)

print(prevalencia.to_string(index=False))

prevalencia.to_csv(
    destino / "F20_prevalencia_enfermedades_python.csv",
    index=False
)


# ============================================================
# 6. MORTALIDAD SEGUN NUMERO DE ENFERMEDADES
# ============================================================

carga = (
    datos.groupby("n_enfermedades_fisicas")
    .agg(
        egresos=("id_insp", "size"),
        defunciones=("defuncion_audit", "sum")
    )
    .reset_index()
)

carga["mortalidad_pct"] = (
    100 * carga["defunciones"] / carga["egresos"]
)

referencia_carga = [
    (0, 83681, 658),
    (1, 6023, 345),
    (2, 1638, 106),
    (3, 393, 30),
    (4, 55, 6),
    (5, 4, 0)
]

for numero, egresos, muertes in referencia_carga:

    fila = carga.loc[
        carga["n_enfermedades_fisicas"] == numero
    ].iloc[0]

    comparar(
        "carga", str(numero), "egresos",
        fila["egresos"], egresos
    )

    comparar(
        "carga", str(numero), "defunciones",
        fila["defunciones"], muertes
    )

print("\n" + "=" * 60)
print("MORTALIDAD SEGUN CARGA FISICA")
print("=" * 60)

print(carga.to_string(index=False))

carga.to_csv(
    destino / "F20_mortalidad_carga_python.csv",
    index=False
)


# ============================================================
# 7. DISTRIBUCION TEMPORAL OBSERVADA
# ============================================================

anios = list(range(2008, 2025))

anual = (
    datos.groupby("anio")
    .agg(
        egresos=("id_insp", "size"),
        casos_mm=("multimorb_fisica", "sum"),
        muertes=("defuncion_audit", "sum")
    )
    .reset_index()
    .sort_values("anio")
)

referencia_anual = np.array([
    [6372, 46, 46],
    [5912, 47, 34],
    [5660, 29, 39],
    [5859, 50, 52],
    [5728, 76, 43],
    [5655, 116, 46],
    [5666, 128, 54],
    [5800, 132, 78],
    [6155, 174, 62],
    [6037, 139, 54],
    [6003, 162, 76],
    [5734, 160, 78],
    [3571, 130, 111],
    [3873, 148, 98],
    [4357, 177, 91],
    [4686, 173, 86],
    [4726, 203, 97]
])

if anual["anio"].tolist() != anios:
    raise ValueError("Distribucion anual incompleta")

for i, fila in enumerate(anual.itertuples()):

    for j, metrica in enumerate([
        "egresos", "casos_mm", "muertes"
    ]):

        comparar(
            "anual",
            str(fila.anio),
            metrica,
            getattr(fila, metrica),
            referencia_anual[i, j]
        )

anual["mm_cruda"] = (
    100 * anual["casos_mm"] / anual["egresos"]
)

anual["mort_cruda"] = (
    100 * anual["muertes"] / anual["egresos"]
)


# ============================================================
# 8. MUESTRA COMUN PARA MODELOS TEMPORALES
# ============================================================

muestra = datos.loc[
    datos["sexo_n"].isin([1, 2])
].copy()

muestra["f20_secundaria"] = (
    muestra["posicion_f20"] == 2
).astype(int)

muestra["edad2"] = muestra["edad_anios"] ** 2

elementos_modelo = [
    "edad_anios",
    "sexo_n",
    "anio",
    "clues",
    "posicion_f20",
    "multimorb_fisica",
    "defuncion_audit"
]

if muestra[elementos_modelo].isna().any().any():
    raise ValueError("Datos ausentes en la muestra temporal")

referencia = pd.read_stata(
    archivo_stata,
    columns=["id_insp", "sexo_n"],
    convert_categoricals=False
)

referencia = referencia.loc[
    referencia["sexo_n"].isin([1, 2])
]

ids_python = set(muestra["id_insp"].astype(str))
ids_stata = set(referencia["id_insp"].astype(str))

discordancias_muestra = len(
    ids_python.symmetric_difference(ids_stata)
)

comparar(
    "muestra",
    "temporal",
    "discordancias_id",
    discordancias_muestra,
    0
)

comparar(
    "muestra",
    "temporal",
    "egresos",
    len(muestra),
    91788
)

grupos, establecimientos = pd.factorize(
    muestra["clues"]
)

G = len(establecimientos)

comparar(
    "muestra",
    "temporal",
    "establecimientos",
    G,
    1013
)

print("\n" + "=" * 60)
print("MUESTRA DE MODELOS TEMPORALES")
print("=" * 60)

print("Egresos:", len(muestra))
print("Establecimientos:", G)
print("Discordancias de identificadores:", discordancias_muestra)


# ============================================================
# 9. MATRIZ DE DISENO
# ============================================================

X = pd.DataFrame(index=muestra.index)

for anio in anios[1:]:

    X[f"anio_{anio}"] = (
        muestra["anio"] == anio
    ).astype(float)

X["edad_anios"] = muestra["edad_anios"].astype(float)
X["edad2"] = muestra["edad2"].astype(float)

X["sexo_2"] = (
    muestra["sexo_n"] == 2
).astype(float)

X["f20_secundaria"] = (
    muestra["f20_secundaria"].astype(float)
)

X["_cons"] = 1.0

nombres = X.columns.tolist()

X_np = X.to_numpy(dtype=float)

z95 = norm.ppf(0.975)


# ============================================================
# 10. REFERENCIAS ORIGINALES DE LOS MODELOS
# ============================================================

# Orden:
# 2009-2024, edad, edad2, sexo, F20 secundaria, constante.
# Columnas: coeficiente y error estandar agrupado.

ref_coef_mm = np.loadtxt(StringIO("""
0.0099423 0.2807971
-0.4346126 0.4095883
0.0448227 0.3114274
0.4219361 0.1623453
0.8576704 0.2132483
0.8637928 0.2414545
0.8651233 0.247625
1.080803 0.2949038
0.8961819 0.2198612
1.021034 0.2391874
0.9831425 0.1837409
1.022719 0.2095423
0.9893123 0.254265
0.9225753 0.1886882
0.8460757 0.1908381
0.9801752 0.2241841
0.103436 0.0116334
-0.0005864 0.000113
0.3085907 0.0790604
2.085492 0.4025721
-8.6661 0.588647
"""))

ref_coef_mort = np.loadtxt(StringIO("""
-0.3760967 0.2333429
-0.1504222 0.1841178
0.0299003 0.2127785
-0.2868031 0.2569974
-0.2375587 0.2408335
-0.2397804 0.2257142
0.1580542 0.2056533
-0.2235708 0.2478404
-0.2837548 0.2489983
-0.0060282 0.228713
-0.0596204 0.2215194
0.5890302 0.2154564
0.1880599 0.2151258
-0.1935751 0.2191587
-0.2952559 0.2328686
-0.2303007 0.2343859
0.0701841 0.0121855
-0.0001121 0.0001234
-0.2168059 0.1167629
2.770786 0.2842403
-8.358937 0.5116502
"""))

# Margenes de Stata.
# Columnas:
# probabilidad, error estandar, IC95 inferior, IC95 superior.

ref_margenes_mm = np.loadtxt(StringIO("""
0.0110083 0.0022209 0.0066554 0.0153612
0.0111126 0.0021220 0.0069535 0.0152717
0.0072618 0.0020250 0.0032929 0.0112308
0.0114859 0.0022008 0.0071724 0.0157995
0.0163546 0.0024067 0.0116375 0.0210717
0.0243436 0.0077423 0.0091689 0.0395183
0.0244777 0.0083245 0.0081619 0.0407935
0.0245069 0.0080826 0.0086654 0.0403485
0.0296856 0.0107455 0.0086247 0.0507464
0.0251985 0.0068561 0.0117608 0.0386362
0.0281600 0.0092730 0.0099852 0.0463349
0.0272297 0.0071854 0.0131466 0.0413128
0.0282021 0.0046521 0.0190841 0.0373200
0.0273793 0.0038061 0.0199195 0.0348391
0.0258000 0.0038567 0.0182410 0.0333591
0.0240914 0.0032279 0.0177648 0.0304179
0.0271581 0.0028865 0.0215005 0.0328156
"""))

ref_margenes_mort = np.loadtxt(StringIO("""
0.0133876 0.0025345 0.0084201 0.0183551
0.0095886 0.0015879 0.0064764 0.0127009
0.0117304 0.0020128 0.0077853 0.0156754
0.0137409 0.0019724 0.0098749 0.0176068
0.0103896 0.0019413 0.0065848 0.0141944
0.0108569 0.0020410 0.0068566 0.0148572
0.0108354 0.0016039 0.0076919 0.0139789
0.0153501 0.0020256 0.0113800 0.0193203
0.0109930 0.0013875 0.0082736 0.0137124
0.0104180 0.0017173 0.0070522 0.0137838
0.0133174 0.0015684 0.0102434 0.0163914
0.0127073 0.0019278 0.0089288 0.0164858
0.0220333 0.0026203 0.0168976 0.0271689
0.0157501 0.0017528 0.0123147 0.0191855
0.0112902 0.0014198 0.0085074 0.0140729
0.0103113 0.0012858 0.0077911 0.0128314
0.0109273 0.0014890 0.0080090 0.0138456
"""))


# ============================================================
# 11. AJUSTE DE LOS MODELOS TEMPORALES
# ============================================================

coeficientes = []
margenes = []

especificaciones = [
    (
        "tendencia_mm",
        "multimorb_fisica",
        -7935.1054,
        ref_coef_mm,
        ref_margenes_mm
    ),
    (
        "tendencia_mortalidad",
        "defuncion_audit",
        -4346.6343,
        ref_coef_mort,
        ref_margenes_mort
    )
]

for nombre, desenlace, ll_stata, ref_coef, ref_margenes in especificaciones:

    y = muestra[desenlace].to_numpy(dtype=float)

    resultado = sm.Logit(
        y,
        X_np
    ).fit(
        method="newton",
        maxiter=100,
        tol=1e-10,
        disp=False,
        cov_type="cluster",
        cov_kwds={
            "groups": grupos,
            "use_correction": False
        }
    )

    if not resultado.mle_retvals["converged"]:
        raise RuntimeError(f"El modelo {nombre} no convergio")

    beta = np.asarray(resultado.params)

    # Correccion por numero de conglomerados
    # empleada por logit, vce(cluster) en Stata.

    V = (
        np.asarray(resultado.cov_params())
        * G / (G - 1)
    )

    se = np.sqrt(np.diag(V))

    comparar(
        "modelos",
        nombre,
        "log_verosimilitud",
        resultado.llf,
        ll_stata,
        0.0001
    )

    print("\n" + "=" * 60)
    print("MODELO:", nombre)
    print("=" * 60)

    print("Observaciones:", len(y))
    print("Eventos:", int(y.sum()))
    print("Log-verosimilitud:", resultado.llf)

    for i, variable in enumerate(nombres):

        coeficientes.append({
            "modelo": nombre,
            "variable": variable,
            "coeficiente": beta[i],
            "se": se[i],
            "OR": np.exp(beta[i]),
            "IC95_inferior": np.exp(beta[i] - z95 * se[i]),
            "IC95_superior": np.exp(beta[i] + z95 * se[i]),
            "p_value": 2 * norm.sf(abs(beta[i] / se[i]))
        })

        comparar(
            "modelos",
            f"{nombre}_{variable}",
            "coeficiente",
            beta[i],
            ref_coef[i, 0],
            0.00001
        )

        comparar(
            "modelos",
            f"{nombre}_{variable}",
            "error_estandar",
            se[i],
            ref_coef[i, 1],
            0.00001
        )


    # ========================================================
    # 12. MARGENES PREDICTIVOS POR ANIO
    # Equivalente a margins anio en Stata.
    # ========================================================

    for i, anio in enumerate(anios):

        X_cf = X_np.copy()

        # Reiniciar los indicadores anuales.
        X_cf[:, :16] = 0

        if anio != 2008:
            X_cf[:, nombres.index(f"anio_{anio}")] = 1

        p = expit(X_cf @ beta)

        probabilidad = p.mean()

        gradiente = (
            X_cf * (p * (1 - p))[:, None]
        ).mean(axis=0)

        varianza = float(
            gradiente @ V @ gradiente
        )

        if varianza < -1e-12:
            raise ValueError("Varianza negativa del margen")

        se_margen = np.sqrt(max(varianza, 0))

        inferior = probabilidad - z95 * se_margen
        superior = probabilidad + z95 * se_margen

        margenes.append({
            "modelo": nombre,
            "anio": anio,
            "probabilidad": probabilidad,
            "se": se_margen,
            "IC95_inferior": inferior,
            "IC95_superior": superior
        })

        calculados = [
            probabilidad,
            se_margen,
            inferior,
            superior
        ]

        for j, metrica in enumerate([
            "probabilidad",
            "se",
            "IC95_inferior",
            "IC95_superior"
        ]):

            comparar(
                "margenes",
                f"{nombre}_{anio}",
                metrica,
                calculados[j],
                ref_margenes[i, j],
                0.0000003
            )


# ============================================================
# 13. EXPORTACION DE MODELOS Y MARGENES
# ============================================================

coeficientes = pd.DataFrame(coeficientes)
margenes = pd.DataFrame(margenes)

coeficientes.to_csv(
    destino / "F20_tendencias_coeficientes_python.csv",
    index=False
)

margenes.to_csv(
    destino / "F20_tendencias_margenes_python.csv",
    index=False
)

print("\n" + "=" * 60)
print("PROBABILIDADES ANUALES ESTANDARIZADAS")
print("=" * 60)

print(margenes.to_string(index=False))


# ============================================================
# 14. DATOS PARA FIGURA 2
# ============================================================

figura2 = anual.copy()

for modelo, prefijo in [
    ("tendencia_mm", "mm"),
    ("tendencia_mortalidad", "mort")
]:

    sub = (
        margenes.loc[margenes["modelo"] == modelo]
        .set_index("anio")
    )

    figura2[f"{prefijo}_aj"] = (
        figura2["anio"].map(sub["probabilidad"]) * 100
    )

    figura2[f"{prefijo}_li"] = (
        figura2["anio"].map(sub["IC95_inferior"]) * 100
    )

    figura2[f"{prefijo}_ls"] = (
        figura2["anio"].map(sub["IC95_superior"]) * 100
    )

print("\n" + "=" * 60)
print("DATOS RECONSTRUIDOS PARA FIGURA 2")
print("=" * 60)

print(figura2.round(4).to_string(index=False))

figura2.to_csv(
    destino / "F20_figura2_python.csv",
    index=False
)


# ============================================================
# 15. AUDITORIA FINAL
# ============================================================

validacion = pd.DataFrame(comparaciones)

validacion.to_csv(
    destino / "F20_validacion_descriptivos_tendencias.csv",
    index=False
)

resumen = (
    validacion.groupby("bloque")["concordante"]
    .agg(["size", "sum"])
    .rename(columns={
        "size": "comparaciones",
        "sum": "concordantes"
    })
)

resumen["discordancias"] = (
    resumen["comparaciones"]
    - resumen["concordantes"]
)

print("\n" + "=" * 60)
print("VALIDACION CRUZADA PYTHON-STATA")
print("=" * 60)

print(resumen.to_string())

discordancias = validacion.loc[
    ~validacion["concordante"]
]

print("\nTotal de comparaciones:", len(validacion))
print("Total de discordancias:", len(discordancias))

if not discordancias.empty:

    print("\nESTIMACIONES DISCORDANTES")
    print(discordancias.to_string(index=False))

    raise ValueError(
        "Existen resultados pendientes de validacion"
    )

print("\n" + "=" * 60)
print("DESCRIPTIVOS Y TENDENCIAS VALIDADOS")
print("=" * 60)

print("Tiempo:", round(perf_counter() - inicio, 2), "segundos")
