from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
from pathlib import Path
from time import perf_counter
from io import StringIO

import numpy as np
import pandas as pd
import statsmodels.api as sm

from scipy.special import expit
from scipy.stats import norm, chi2

inicio = perf_counter()

# ============================================================
# 01. RUTAS
# ============================================================

root = F20_ROOT
destino = F20_OUTPUT

archivo_base = destino / "F20_seleccion_analitica_python.csv"

archivo_auditoria = (
    destino / "F20_auditoria_covariables_python.csv"
)

base = pd.read_csv(
    archivo_base,
    dtype={"id_insp": str, "clues": str}
)

auditoria = pd.read_csv(
    archivo_auditoria,
    dtype={"id_insp": str}
)

if len(base) != 94072:
    raise ValueError("Universo inicial incorrecto")

if not base["id_insp"].is_unique:
    raise ValueError("IDs duplicados en base principal")

if not auditoria["id_insp"].is_unique:
    raise ValueError("IDs duplicados en auditoria")

if set(base["id_insp"]) != set(auditoria["id_insp"]):
    raise ValueError("Universos de auditoria diferentes")

# Recuperar variables auditadas

for variable in ["qc_temporal", "estancia_dias"]:

    if variable not in auditoria.columns:
        if variable in base.columns:
            continue
        raise ValueError(f"Variable ausente: {variable}")

    if variable in base.columns:
        base = base.drop(columns=variable)

    base = base.merge(
        auditoria[["id_insp", variable]],
        on="id_insp",
        how="left",
        validate="one_to_one"
    )

requeridas = [
    "elegible",
    "sexo_n",
    "edad_anios",
    "anio",
    "posicion_f20",
    "defuncion_audit",
    "clues",
    "multimorb_fisica",
    "mm_cooper",
    "qc_temporal",
    "estancia_dias"
]

for variable in requeridas:
    if variable not in base.columns:
        raise ValueError(f"Variable ausente: {variable}")


# ============================================================
# 02. MUESTRAS DE SENSIBILIDAD
# ============================================================

base["muestra_sensibilidad"] = (
    base["elegible"].eq(1)
    & base["sexo_n"].isin([1, 2])
).astype(int)

base["muestra_estancia"] = (
    base["muestra_sensibilidad"].eq(1)
    & base["estancia_dias"].notna()
    & base["estancia_dias"].le(365)
).astype(int)

base["muestra_temporal"] = (
    base["muestra_sensibilidad"].eq(1)
    & base["qc_temporal"].eq(0)
).astype(int)

base["periodo_sens"] = (
    base["anio"].ge(2020)
).astype(int)

base["mm_periodo_interaccion"] = (
    base["multimorb_fisica"]
    * base["periodo_sens"]
)

comun = base["muestra_sensibilidad"].eq(1)

estancia = base["muestra_estancia"].eq(1)

temporal = base["muestra_temporal"].eq(1)

calidad = estancia & temporal

principal = comun & base["posicion_f20"].eq(1)

secundaria = comun & base["posicion_f20"].eq(2)

pre = comun & base["periodo_sens"].eq(0)

post_original = comun & base["periodo_sens"].eq(1)


# ============================================================
# 03. PREDICCION PERFECTA EN PERIODO POST
# ============================================================

# Stata excluyó los 17 egresos con F20 en ambas
# posiciones, puesto que no registraban defunciones.

excluidos = base.loc[
    post_original
    & base["posicion_f20"].eq(3)
].copy()

if len(excluidos) != 17:
    raise ValueError("Exclusion por separacion discordante")

if excluidos["defuncion_audit"].sum() != 0:
    raise ValueError("Defunciones inesperadas")

if excluidos["multimorb_fisica"].sum() != 0:
    raise ValueError("Multimorbilidad inesperada")

post = (
    post_original
    & ~base["posicion_f20"].eq(3)
)

print("=" * 60)
print("AUDITORIA DE MUESTRAS")
print("=" * 60)

muestras = {
    "comun": comun,
    "estancia": estancia,
    "temporal": temporal,
    "calidad": calidad,
    "principal": principal,
    "secundaria": secundaria,
    "pre": pre,
    "post_original": post_original,
    "post": post
}

for nombre, mascara in muestras.items():

    datos = base.loc[mascara]

    print(
        nombre,
        "| Egresos:", len(datos),
        "| Defunciones:",
        int(datos["defuncion_audit"].sum()),
        "| Hospitales:",
        datos["clues"].nunique()
    )

print(
    "\nExcluidos por prediccion perfecta:",
    len(excluidos)
)


# ============================================================
# 04. REFERENCIAS ORIGINALES STATA
# ============================================================

# N, defunciones, conglomerados, log-verosimilitud,
# OR de la exposición y error estándar del OR.

referencias = {

    "sens_referencia":
        (91788, 1145, 1013, -4343.3615,
         0.8548164, 0.0939078),

    "sens_cooper_m0":
        (91788, 1145, 1013, -5916.2653,
         9.727363, 1.564860),

    "sens_cooper_m1":
        (91788, 1145, 1013, -5169.2079,
         3.293198, 0.5905513),

    "sens_cooper_m2":
        (91788, 1145, 1013, -5091.3666,
         2.849112, 0.452204),

    "sens_cooper_m3":
        (91788, 1145, 1013, -4344.5601,
         1.022682, 0.109592),

    "sens_cooper_m4":
        (91788, 1145, 1013, -4314.6285,
         5.455611, 1.510487),

    "sens_estancia_m2":
        (90900, 959, 1013, -4506.9889,
         2.452771, 0.4160955),

    "sens_estancia_m3":
        (90900, 959, 1013, -3459.7499,
         0.8734839, 0.0957722),

    "sens_temporal_m2":
        (91679, 1112, 1013, -5047.8425,
         2.139063, 0.3519065),

    "sens_temporal_m3":
        (91679, 1112, 1013, -4220.6217,
         0.8411795, 0.0908754),

    "sens_calidad_m3":
        (90867, 958, 1013, -3456.8393,
         0.8648882, 0.0950069),

    "sens_f20_principal":
        (75561, 257, 620, -1341.0406,
         1.952009, 0.6653755),

    "sens_f20_secundario":
        (10070, 861, 876, -2726.9239,
         0.8271504, 0.0910009),

    "sens_periodo_pre":
        (70576, 662, 636, -2680.2868,
         1.220122, 0.1750656),

    "sens_periodo_post":
        (21195, 483, 804, -1648.429,
         0.5795016, 0.1020485),

    "sens_periodo_interaccion":
        (91788, 1145, 1013, -4334.2157,
         1.268518, 0.177611)

}


# ============================================================
# 05. ESPECIFICACIONES DE MODELOS
# ============================================================

# Nivel 0: exposición
# Nivel 1: edad, edad cuadrática, sexo
# Nivel 2: ajuste adicional por año categórico
# Nivel 3: ajuste adicional por posición F20

mm = "multimorb_fisica"

cooper = "mm_cooper"

especificaciones = [

    ("sens_referencia", comun, mm, 3, None),

    ("sens_cooper_m0", comun, cooper, 0, None),

    ("sens_cooper_m1", comun, cooper, 1, None),

    ("sens_cooper_m2", comun, cooper, 2, None),

    ("sens_cooper_m3", comun, cooper, 3, None),

    ("sens_cooper_m4", comun, cooper, 3, "posicion"),

    ("sens_estancia_m2", estancia, mm, 2, None),

    ("sens_estancia_m3", estancia, mm, 3, None),

    ("sens_temporal_m2", temporal, mm, 2, None),

    ("sens_temporal_m3", temporal, mm, 3, None),

    ("sens_calidad_m3", calidad, mm, 3, None),

    ("sens_f20_principal", principal, mm, 2, None),

    ("sens_f20_secundario", secundaria, mm, 2, None),

    ("sens_periodo_pre", pre, mm, 3, None),

    ("sens_periodo_post", post, mm, 3, None),

    ("sens_periodo_interaccion", comun, mm, 3, "periodo")

]


# ============================================================
# 06. MATRIZ DE DISEÑO
# ============================================================

def construir_X(datos, exposicion, nivel, interaccion):

    X = pd.DataFrame(index=datos.index)

    X["const"] = 1.0

    X[exposicion] = datos[exposicion].astype(float)

    if nivel >= 1:

        X["edad_anios"] = datos["edad_anios"]

        X["edad2"] = datos["edad_anios"] ** 2

        X["sexo_2"] = datos["sexo_n"].eq(2).astype(float)

    if nivel >= 2:

        # Año categórico, con el menor año observado
        # como categoría de referencia.

        anios = sorted(datos["anio"].unique())

        for anio in anios[1:]:

            X[f"anio_{int(anio)}"] = (
                datos["anio"].eq(anio)
            ).astype(float)

    if nivel >= 3:

        posiciones = sorted(
            datos["posicion_f20"].unique()
        )

        for posicion in posiciones[1:]:

            X[f"posicion_{int(posicion)}"] = (
                datos["posicion_f20"].eq(posicion)
            ).astype(float)

    if interaccion == "posicion":

        for posicion in [2, 3]:

            X[f"mm_pos_{posicion}"] = (
                datos[exposicion]
                * datos["posicion_f20"].eq(posicion)
            ).astype(float)

    if interaccion == "periodo":

        # Especificación final corregida.
        # No se añade el efecto principal del periodo,
        # porque ya se encuentra representado por el año.

        X["mm_periodo_interaccion"] = (
            datos[exposicion]
            * datos["periodo_sens"]
        ).astype(float)

    return X.astype(float)


# ============================================================
# 07. FUNCIONES ESTADISTICAS
# ============================================================

z95 = norm.ppf(0.975)


def concordante(a, b):

    return bool(
        np.isclose(
            a,
            b,
            atol=2e-6,
            rtol=2e-5
        )
    )


def ajustar(datos, exposicion, nivel, interaccion):

    variables = [
        exposicion,
        "defuncion_audit",
        "edad_anios",
        "sexo_n",
        "anio",
        "posicion_f20",
        "clues"
    ]

    if datos[variables].isna().any().any():
        raise ValueError("Valores ausentes en muestra")

    X = construir_X(
        datos,
        exposicion,
        nivel,
        interaccion
    )

    y = datos["defuncion_audit"].astype(float)

    grupos = pd.factorize(datos["clues"])[0]

    G = len(np.unique(grupos))

    if np.linalg.matrix_rank(X.to_numpy()) != X.shape[1]:
        raise ValueError("Matriz de diseño no identificable")

    resultado = sm.Logit(y, X).fit(
        method="newton",
        maxiter=150,
        tol=1e-10,
        disp=False,
        cov_type="cluster",
        cov_kwds={
            "groups": grupos,
            "use_correction": False
        }
    )

    if not resultado.mle_retvals["converged"]:
        raise ValueError("Modelo no convergente")

    beta = np.asarray(resultado.params)

    # Corrección finita compatible con Stata.

    V = (
        np.asarray(resultado.cov_params())
        * G / (G - 1)
    )

    return resultado, X, beta, V, G


def estimacion_OR(b, se):

    OR = np.exp(b)

    return {
        "OR": OR,
        "se_OR": OR * se,
        "IC95_inf": np.exp(b - z95 * se),
        "IC95_sup": np.exp(b + z95 * se),
        "p": 2 * norm.sf(abs(b / se))
    }


def margen(
    X,
    datos,
    beta,
    V,
    exposicion,
    valor,
    interaccion=None,
    posicion=None
):

    X_cf = X.copy()

    X_cf[exposicion] = float(valor)

    if interaccion == "posicion":

        for k in [2, 3]:

            X_cf[f"mm_pos_{k}"] = (
                valor
                * datos["posicion_f20"].eq(k)
            ).astype(float)

    if interaccion == "periodo":

        X_cf["mm_periodo_interaccion"] = (
            valor * datos["periodo_sens"]
        )

    if posicion is not None:

        X_cf = X_cf.loc[
            datos["posicion_f20"].eq(posicion)
        ]

    M = X_cf.to_numpy()

    prob = expit(M @ beta)

    riesgo = prob.mean()

    gradiente = (
        M * (prob * (1 - prob))[:, None]
    ).mean(axis=0)

    se = np.sqrt(
        max(gradiente @ V @ gradiente, 0)
    )

    return riesgo, se, gradiente


def contrastes_riesgo(m0, m1, V):

    p0, se0, g0 = m0

    p1, se1, g1 = m1

    RD = p1 - p0

    g_RD = g1 - g0

    se_RD = np.sqrt(
        max(g_RD @ V @ g_RD, 0)
    )

    RR = p1 / p0

    g_logRR = g1 / p1 - g0 / p0

    se_logRR = np.sqrt(
        max(g_logRR @ V @ g_logRR, 0)
    )

    return {

        "prob_no_mm": p0,

        "prob_mm": p1,

        "se_prob_no_mm": se0,

        "se_prob_mm": se1,

        "RD": RD,

        "se_RD": se_RD,

        "RD_inf": RD - z95 * se_RD,

        "RD_sup": RD + z95 * se_RD,

        "p_RD": 2 * norm.sf(abs(RD / se_RD)),

        "RR": RR,

        "se_RR": RR * se_logRR,

        "RR_inf": np.exp(
            np.log(RR) - z95 * se_logRR
        ),

        "RR_sup": np.exp(
            np.log(RR) + z95 * se_logRR
        ),

        "p_RR": 2 * norm.sf(
            abs(np.log(RR) / se_logRR)
        )

    }


# ============================================================
# 08. RESULTADOS Y VALIDACIONES
# ============================================================

resultados = []

validacion = []

coeficientes = []

interacciones = []

pruebas = []

muestras_estimacion = base[["id_insp"]].copy()

print("\n" + "=" * 60)
print("MODELOS DE SENSIBILIDAD")
print("=" * 60)


for nombre, mascara, exposicion, nivel, interaccion in especificaciones:

    datos = base.loc[mascara].copy()

    resultado, X, beta, V, G = ajustar(
        datos,
        exposicion,
        nivel,
        interaccion
    )

    N = len(datos)

    eventos = int(datos["defuncion_audit"].sum())

    se = np.sqrt(np.diag(V))

    columnas = list(X.columns)

    j = columnas.index(exposicion)

    efecto = estimacion_OR(beta[j], se[j])

    fila = {
        "modelo": nombre,
        "exposicion": exposicion,
        "N": N,
        "eventos": eventos,
        "hospitales": G,
        "loglik": resultado.llf,
        **efecto
    }

    muestras_estimacion[nombre] = (
        mascara.astype(int)
    )

    N_ref, ev_ref, G_ref, ll_ref, OR_ref, SE_ref = (
        referencias[nombre]
    )

    validacion.append({

        "modelo": nombre,

        "N_ok": N == N_ref,

        "eventos_ok": eventos == ev_ref,

        "hospitales_ok": G == G_ref,

        "loglik_ok": np.isclose(
            resultado.llf,
            ll_ref,
            atol=0.001,
            rtol=0
        ),

        "OR_python": efecto["OR"],

        "OR_stata": OR_ref,

        "se_python": efecto["se_OR"],

        "se_stata": SE_ref,

        "OR_ok": concordante(
            efecto["OR"], OR_ref
        ),

        "se_ok": concordante(
            efecto["se_OR"], SE_ref
        )

    })

    # Exportación de todos los coeficientes.

    for k, variable in enumerate(columnas):

        coeficientes.append({

            "modelo": nombre,

            "variable": variable,

            "beta": beta[k],

            "se_beta": se[k],

            **estimacion_OR(beta[k], se[k])

        })

    # Modelos sin interacción.

    if interaccion is None:

        m0 = margen(
            X, datos, beta, V, exposicion, 0
        )

        m1 = margen(
            X, datos, beta, V, exposicion, 1
        )

        fila.update(
            contrastes_riesgo(m0, m1, V)
        )

    # ========================================================
    # 09. INTERACCION ADMISSION POR POSICION F20
    # ========================================================

    if interaccion == "posicion":

        ref_posiciones = {

            1: {
                "OR": 5.455611,
                "se_OR": 1.510487,
                "p0": 0.0031886,
                "se0": 0.0009502,
                "p1": 0.0168707,
                "se1": 0.0054126,
                "RD": 0.0136821,
                "se_RD": 0.0048858,
                "RR": 5.290984,
                "se_RR": 1.440326
            },

            2: {
                "OR": 0.8490365,
                "se_OR": 0.0874847,
                "p0": 0.0878437,
                "se0": 0.0035669,
                "p1": 0.0765112,
                "se1": 0.006286,
                "RD": -0.0113325,
                "se_RD": 0.0068331,
                "RR": 0.8709922,
                "se_RR": 0.0757998
            },

            3: {
                "OR": 21.71427,
                "se_OR": 11.98409,
                "p0": 0.0033341,
                "se0": 0.0010587,
                "p1": 0.0637537,
                "se1": 0.0269863,
                "RD": 0.0604195,
                "se_RD": 0.0269305,
                "RR": 19.12153,
                "se_RR": 9.761122
            }

        }

        indices = [
            columnas.index("mm_pos_2"),
            columnas.index("mm_pos_3")
        ]

        b_interaccion = beta[indices]

        V_interaccion = V[np.ix_(indices, indices)]

        wald = float(
            b_interaccion
            @ np.linalg.solve(
                V_interaccion,
                b_interaccion
            )
        )

        pruebas.append({

            "modelo": nombre,

            "prueba": "Wald global",

            "chi2": wald,

            "gl": 2,

            "p": chi2.sf(wald, 2),

            "concordante": abs(wald - 67.89) <= 0.0051

        })

        for posicion in [1, 2, 3]:

            L = np.zeros(len(beta))

            L[j] = 1

            if posicion != 1:

                L[columnas.index(
                    f"mm_pos_{posicion}"
                )] = 1

            b = L @ beta

            se_b = np.sqrt(L @ V @ L)

            efecto_posicion = estimacion_OR(b, se_b)

            m0 = margen(
                X, datos, beta, V,
                exposicion, 0,
                interaccion="posicion",
                posicion=posicion
            )

            m1 = margen(
                X, datos, beta, V,
                exposicion, 1,
                interaccion="posicion",
                posicion=posicion
            )

            riesgos = contrastes_riesgo(m0, m1, V)

            ref = ref_posiciones[posicion]

            valores_ok = all([

                concordante(
                    efecto_posicion["OR"], ref["OR"]
                ),

                concordante(
                    efecto_posicion["se_OR"], ref["se_OR"]
                ),

                concordante(m0[0], ref["p0"]),

                concordante(m0[1], ref["se0"]),

                concordante(m1[0], ref["p1"]),

                concordante(m1[1], ref["se1"]),

                concordante(riesgos["RD"], ref["RD"]),

                concordante(riesgos["se_RD"], ref["se_RD"]),

                concordante(riesgos["RR"], ref["RR"]),

                concordante(riesgos["se_RR"], ref["se_RR"])

            ])

            interacciones.append({

                "modelo": nombre,

                "estrato": posicion,

                **efecto_posicion,

                **riesgos,

                "concordante": valores_ok

            })

    # ========================================================
    # 10. INTERACCION TEMPORAL CORREGIDA
    # ========================================================

    if interaccion == "periodo":

        k = columnas.index("mm_periodo_interaccion")

        ref_periodo = {

            "2008-2019": (1.268518, 0.177611),

            "2020-2024": (0.5424293, 0.0951007),

            "interaccion": (0.4276088, 0.0970133)

        }

        for estrato in [
            "2008-2019",
            "2020-2024",
            "interaccion"
        ]:

            L = np.zeros(len(beta))

            if estrato == "2008-2019":

                L[j] = 1

            elif estrato == "2020-2024":

                L[j] = 1

                L[k] = 1

            else:

                L[k] = 1

            b = L @ beta

            se_b = np.sqrt(L @ V @ L)

            efecto_periodo = estimacion_OR(b, se_b)

            OR_ref, SE_ref = ref_periodo[estrato]

            interacciones.append({

                "modelo": nombre,

                "estrato": estrato,

                **efecto_periodo,

                "concordante": (

                    concordante(
                        efecto_periodo["OR"],
                        OR_ref
                    )

                    and concordante(
                        efecto_periodo["se_OR"],
                        SE_ref
                    )

                )

            })

        wald = beta[k] ** 2 / V[k, k]

        pruebas.append({

            "modelo": nombre,

            "prueba": "Interaccion temporal",

            "chi2": wald,

            "gl": 1,

            "p": chi2.sf(wald, 1),

            "concordante": (

                abs(wald - 14.02) <= 0.0051

                and abs(
                    chi2.sf(wald, 1) - 0.0002
                ) <= 0.000051

            )

        })

    resultados.append(fila)

    print(
        nombre,
        "| N:", N,
        "| OR:", round(efecto["OR"], 7),
        "| SE:", round(efecto["se_OR"], 7),
        "| LL:", round(resultado.llf, 5)
    )


# ============================================================
# 11. REFERENCIAS DE MARGENES Y CONTRASTES
# ============================================================

# Resultados extraídos del registro Stata original.
# Se conserva la precisión disponible en dicho registro.

texto_referencia = """
modelo prob_no_mm prob_mm RD RD_inf RD_sup p_RD RR RR_inf RR_sup p_RR
sens_referencia .0126875 .0110571 -.0016304 -.00382 .0005591 .1444393 .8714941 .7207575 1.053755 .1557323
sens_cooper_m0 .0106273 .0946013 .083974 .0631822 .1047658 2.45e-15 8.901743 6.46734 12.25249 0
sens_cooper_m1 .0111244 .0337239 .0225995 .0144622 .0307367 5.23e-08 3.031531 2.151469 4.271583 2.31e-10
sens_cooper_m2 .0112429 .0296586 .0184157 .0118391 .0249922 4.06e-08 2.637983 1.961549 3.547683 1.39e-10
sens_cooper_m3 .0124367 .0126828 .0002461 -.0020658 .002558 .834745 1.019786 .8489649 1.224979 .8340823
sens_estancia_m2 .0097665 .0227611 .0129946 .0061267 .0198625 .0002086 2.330518 1.699949 3.194986 1.47e-07
sens_estancia_m3 .0107239 .0095135 -.0012105 -.0030729 .0006519 .2027069 .8871223 .732825 1.073907 .2192342
sens_temporal_m2 .0114001 .0231967 .0117966 .005298 .0182951 .0003739 2.034772 1.500963 2.758429 4.74e-06
sens_temporal_m3 .0123613 .0106105 -.0017508 -.0038369 .0003353 .0999806 .8583646 .711165 1.036032 .1115713
sens_calidad_m3 .010729 .0094346 -.0012944 -.0031492 .0005604 .1713797 .8793541 .7260645 1.065007 .1883324
sens_f20_principal .003317 .0062371 .0029201 -.0004729 .006313 .0916387 1.880339 .9876704 3.579814 .0545808
sens_f20_secundario .0876509 .0741836 -.0134672 -.0280028 .0010683 .0693828 .8463535 .6993188 1.024303 .0866498
sens_periodo_pre .0091953 .0109542 .0017589 -.0008392 .0043569 .184544 1.191281 .9311436 1.524093 .1637965
sens_periodo_post .0242955 .0150722 -.0092233 -.0142041 -.0042425 .0002841 .6203692 .456094 .8438128 .0023501
"""

referencia_margenes = pd.read_csv(
    StringIO(texto_referencia),
    sep=r"\s+"
)

resultados = pd.DataFrame(resultados)

validacion = pd.DataFrame(validacion)

coeficientes = pd.DataFrame(coeficientes)

interacciones = pd.DataFrame(interacciones)

pruebas = pd.DataFrame(pruebas)

validacion_margenes = []

for _, ref in referencia_margenes.iterrows():

    nombre = ref["modelo"]

    fila = resultados.loc[
        resultados["modelo"].eq(nombre)
    ].iloc[0]

    for variable in referencia_margenes.columns[1:]:

        a = float(fila[variable])

        b = float(ref[variable])

        validacion_margenes.append({

            "modelo": nombre,

            "variable": variable,

            "python": a,

            "stata": b,

            "diferencia": a - b,

            "concordante": concordante(a, b)

        })

validacion_margenes = pd.DataFrame(
    validacion_margenes
)


# ============================================================
# 12. VALIDACION CRUZADA
# ============================================================

print("\n" + "=" * 60)
print("VALIDACION DE MODELOS")
print("=" * 60)

print(validacion.to_string(index=False))

print("\n" + "=" * 60)
print("RESULTADOS DE SENSIBILIDAD")
print("=" * 60)

print(
    resultados[[
        "modelo",
        "N",
        "eventos",
        "OR",
        "IC95_inf",
        "IC95_sup",
        "p",
        "RD",
        "RR"
    ]].to_string(index=False)
)

print("\n" + "=" * 60)
print("INTERACCIONES")
print("=" * 60)

print(
    interacciones[[
        "modelo",
        "estrato",
        "OR",
        "IC95_inf",
        "IC95_sup",
        "p",
        "concordante"
    ]].to_string(index=False)
)

print("\n" + "=" * 60)
print("PRUEBAS DE WALD")
print("=" * 60)

print(pruebas.to_string(index=False))

print("\nValidacion marginal:")

print(
    validacion_margenes.groupby(
        "modelo"
    )["concordante"].agg(["count", "sum"])
)

discordancias = validacion_margenes.loc[
    ~validacion_margenes["concordante"]
]

if len(discordancias):

    print("\nDiscordancias marginales:")

    print(discordancias.to_string(index=False))


# ============================================================
# 13. EXPORTACION
# ============================================================

salidas = {

    "F20_sensitivity_estimates_python.csv":
        resultados,

    "F20_sensitivity_coefficients_python.csv":
        coeficientes,

    "F20_sensitivity_validation_python.csv":
        validacion,

    "F20_sensitivity_margins_validation_python.csv":
        validacion_margenes,

    "F20_sensitivity_interaction_python.csv":
        interacciones,

    "F20_sensitivity_wald_python.csv":
        pruebas,

    "F20_sensitivity_samples_python.csv":
        muestras_estimacion,

    "F20_sensitivity_post_exclusions_python.csv":
        excluidos[[
            "id_insp",
            "anio",
            "posicion_f20",
            "multimorb_fisica",
            "defuncion_audit"
        ]]

}

for nombre, tabla in salidas.items():

    tabla.to_csv(
        destino / nombre,
        index=False,
        encoding="utf-8"
    )


# ============================================================
# 14. ESTADO FINAL
# ============================================================

modelos_ok = validacion[[
    "N_ok",
    "eventos_ok",
    "hospitales_ok",
    "loglik_ok",
    "OR_ok",
    "se_ok"
]].to_numpy().all()

margenes_ok = (
    validacion_margenes["concordante"].all()
)

interacciones_ok = (
    interacciones["concordante"].all()
)

pruebas_ok = pruebas["concordante"].all()

print("\n" + "=" * 60)
print("ESTADO FINAL DE VALIDACION")
print("=" * 60)

print("Modelos estimados:", len(resultados))

print("Modelos concordantes:", modelos_ok)

print("Margenes y contrastes:", margenes_ok)

print("Interacciones concordantes:", interacciones_ok)

print("Pruebas concordantes:", pruebas_ok)

print(
    "Comparaciones marginales:",
    len(validacion_margenes)
)

print("Archivos generados:", len(salidas))

print(
    "Tiempo:",
    round(perf_counter() - inicio, 2),
    "segundos"
)

if not all([
    modelos_ok,
    margenes_ok,
    interacciones_ok,
    pruebas_ok
]):

    raise ValueError(
        "Existen estimaciones pendientes de validacion"
    )

print("\nANALISIS DE SENSIBILIDAD VALIDADOS")
