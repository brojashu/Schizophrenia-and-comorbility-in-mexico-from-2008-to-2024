from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
from pathlib import Path
from time import perf_counter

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

archivo_patrones = destino / "F20_patrones_leiden_python.csv"

archivo_alt = destino / "F20_patrones_leiden_alt_python.csv"

archivo_stata = (
    root
    / "epidemiología descriptiva y análisis de redes"
    / "F20_red_fisica_v1.dta"
)

for archivo in [
    archivo_base,
    archivo_patrones,
    archivo_alt,
    archivo_stata
]:
    if not archivo.is_file():
        raise FileNotFoundError(archivo)


# ============================================================
# 02. CARGA DE BASES
# ============================================================

columnas = [
    "id_insp",
    "elegible",
    "edad_anios",
    "sexo_n",
    "anio",
    "posicion_f20",
    "defuncion_audit",
    "clues"
]

base = pd.read_csv(
    archivo_base,
    usecols=columnas,
    dtype={
        "id_insp": str,
        "clues": str
    }
)

base = base.loc[
    base["elegible"].eq(1)
].copy()

patrones = pd.read_csv(
    archivo_patrones,
    dtype={"id_insp": str}
)

alternativa = pd.read_csv(
    archivo_alt,
    dtype={"id_insp": str}
)

base = base.merge(
    patrones,
    on="id_insp",
    how="inner",
    validate="one_to_one"
)

base = base.merge(
    alternativa[["id_insp", "patron_mm_alt"]],
    on="id_insp",
    how="inner",
    validate="one_to_one"
)

base = base.reset_index(drop=True)

if len(base) != 91794:
    raise ValueError("Numero incorrecto de egresos elegibles")

if not base["id_insp"].is_unique:
    raise ValueError("Identificadores duplicados")

base["anio_c"] = base["anio"] - 2008

base["edad2"] = base["edad_anios"] ** 2


# ============================================================
# 03. CONSTRUCCION DE MUESTRAS
# ============================================================

base["muestra_patrones"] = (
    base["patron_mm"].isin([2, 3, 4])
    & base["sexo_n"].isin([1, 2])
).astype(int)

base["muestra_patrones_b"] = (
    base["patron_mm"].isin([2, 3])
    & base["carga_total"].eq(2)
    & base["sexo_n"].isin([1, 2])
).astype(int)

muestra_a = base.loc[
    base["muestra_patrones"].eq(1)
].copy()

muestra_b = base.loc[
    base["muestra_patrones_b"].eq(1)
].copy()

print("=" * 60)
print("POBLACIONES ANALITICAS")
print("=" * 60)

for nombre, muestra in [
    ("Modelo A", muestra_a),
    ("Modelo B", muestra_b)
]:

    print("\n", nombre)

    print("Egresos:", len(muestra))

    print(
        "Defunciones:",
        int(muestra["defuncion_audit"].sum())
    )

    print(
        "Establecimientos:",
        muestra["clues"].nunique()
    )

    print(
        pd.crosstab(
            muestra["patron_mm"],
            muestra["defuncion_audit"],
            margins=True
        )
    )


if len(muestra_a) != 2059:
    raise ValueError("Muestra A discordante")

if len(muestra_b) != 1616:
    raise ValueError("Muestra B discordante")

if muestra_a["defuncion_audit"].sum() != 141:
    raise ValueError("Defunciones discordantes en A")

if muestra_b["defuncion_audit"].sum() != 105:
    raise ValueError("Defunciones discordantes en B")

if muestra_a["clues"].nunique() != 414:
    raise ValueError("Conglomerados discordantes en A")

if muestra_b["clues"].nunique() != 385:
    raise ValueError("Conglomerados discordantes en B")


# ============================================================
# 04. VALIDACION DE MUESTRAS STATA
# ============================================================

referencia = pd.read_stata(
    archivo_stata,
    convert_categoricals=False
)

referencia["id_insp"] = referencia["id_insp"].astype(str)

if not referencia["id_insp"].is_unique:
    raise ValueError("Identificadores Stata duplicados")

referencia = referencia.set_index("id_insp")

if set(base["id_insp"]) != set(referencia.index):
    raise ValueError("Universos Python y Stata diferentes")

referencia = referencia.reindex(base["id_insp"])

print("\n" + "=" * 60)
print("VALIDACION DE MUESTRAS PYTHON-STATA")
print("=" * 60)

validacion_muestras = []

for variable in [
    "muestra_patrones",
    "muestra_patrones_b"
]:

    if variable not in referencia.columns:
        raise ValueError(
            f"Variable de referencia ausente: {variable}"
        )

    discrepancias = int(
        np.sum(
            base[variable].to_numpy()
            != referencia[variable].to_numpy()
        )
    )

    validacion_muestras.append({
        "variable": variable,
        "discordancias": discrepancias
    })

    print(
        variable,
        "| Discordancias:",
        discrepancias
    )

    if discrepancias:
        raise ValueError(
            f"Muestra discordante: {variable}"
        )


# ============================================================
# 05. FUNCION PARA MATRICES DE DISEÑO
# ============================================================

def construir_X(
    datos,
    variable_patron,
    nivel,
    categorias
):

    X = pd.DataFrame(index=datos.index)

    X["const"] = 1.0

    for categoria in categorias:

        if categoria == 2:
            continue

        X[f"patron_{categoria}"] = (
            datos[variable_patron].eq(categoria)
        ).astype(float)

    if nivel >= 1:

        X["edad_anios"] = datos["edad_anios"]

        X["edad2"] = datos["edad2"]

        X["sexo_2"] = (
            datos["sexo_n"].eq(2)
        ).astype(float)

    if nivel >= 2:

        X["anio_c"] = datos["anio_c"]

    if nivel >= 3:

        X["posicion_2"] = (
            datos["posicion_f20"].eq(2)
        ).astype(float)

        X["posicion_3"] = (
            datos["posicion_f20"].eq(3)
        ).astype(float)

    return X.astype(float)


# ============================================================
# 06. REGRESION LOGISTICA CON VCE DE STATA
# ============================================================

def ajustar_modelo(
    datos,
    variable_patron,
    nivel,
    categorias
):

    requeridas = [
        "defuncion_audit",
        "edad_anios",
        "sexo_n",
        "anio_c",
        "posicion_f20",
        "clues",
        variable_patron
    ]

    if datos[requeridas].isna().any().any():
        raise ValueError(
            "Valores ausentes en muestra analitica"
        )

    if not datos[variable_patron].isin(categorias).all():
        raise ValueError(
            "Categorias inesperadas en muestra analitica"
        )

    X = construir_X(
        datos,
        variable_patron,
        nivel,
        categorias
    )

    y = datos["defuncion_audit"].astype(float)

    grupos = pd.factorize(datos["clues"])[0]

    G = len(np.unique(grupos))

    modelo = sm.Logit(y, X)

    ajuste = modelo.fit(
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

    if not ajuste.mle_retvals["converged"]:
        raise ValueError("Modelo no convergente")

    beta = np.asarray(ajuste.params)

    # Correccion de muestra finita utilizada por Stata

    V = np.asarray(
        ajuste.cov_params()
    ) * G / (G - 1)

    return {
        "ajuste": ajuste,
        "beta": beta,
        "V": V,
        "X": X,
        "datos": datos,
        "variable_patron": variable_patron,
        "nivel": nivel,
        "categorias": categorias,
        "clusters": G
    }


# ============================================================
# 07. REFERENCIAS ORIGINALES STATA
# ============================================================

# Valores transcritos del registro original:
# F20_mortalidad(1).smcl
#
# Formato:
# log-verosimilitud,
# categoria: (OR, error estandar del OR)

referencias = {

    "a0": (
        -511.33609,
        {
            3: (0.664404, 0.1569791),
            4: (1.115510, 0.2666764)
        }
    ),

    "a1": (
        -484.94429,
        {
            3: (0.7090646, 0.1603152),
            4: (1.142859, 0.2625833)
        }
    ),

    "a2": (
        -484.05341,
        {
            3: (0.7030961, 0.1570118),
            4: (1.137277, 0.2588639)
        }
    ),

    "a3": (
        -459.68148,
        {
            3: (0.7816633, 0.1561219),
            4: (1.231111, 0.2757478)
        }
    ),

    "b0": (
        -385.93130,
        {
            3: (0.6192593, 0.1537021)
        }
    ),

    "b1": (
        -366.69270,
        {
            3: (0.6550619, 0.1583974)
        }
    ),

    "b2": (
        -366.35254,
        {
            3: (0.6520460, 0.1564446)
        }
    ),

    "b3": (
        -347.21078,
        {
            3: (0.7228357, 0.1536506)
        }
    ),

    "alt_a3": (
        -456.73123,
        {
            3: (1.796821, 0.3858640),
            4: (1.587338, 0.4282534)
        }
    ),

    "alt_b3": (
        -345.33538,
        {
            3: (1.702861, 0.3661776)
        }
    )

}


# ============================================================
# 08. AJUSTE DE DIEZ MODELOS
# ============================================================

modelos = {}

for nivel in range(4):

    modelos[f"a{nivel}"] = ajustar_modelo(
        muestra_a,
        "patron_mm",
        nivel,
        [2, 3, 4]
    )

    modelos[f"b{nivel}"] = ajustar_modelo(
        muestra_b,
        "patron_mm",
        nivel,
        [2, 3]
    )

modelos["alt_a3"] = ajustar_modelo(
    muestra_a,
    "patron_mm_alt",
    3,
    [2, 3, 4]
)

modelos["alt_b3"] = ajustar_modelo(
    muestra_b,
    "patron_mm_alt",
    3,
    [2, 3]
)


# ============================================================
# 09. VALIDACION DE MUESTRAS DE ESTIMACION
# ============================================================

print("\n" + "=" * 60)
print("MUESTRAS DE ESTIMACION")
print("=" * 60)

for nombre, modelo in modelos.items():

    variable = "_est_patrones_" + nombre

    ids_modelo = set(modelo["datos"]["id_insp"])

    flag_python = (
        base["id_insp"].isin(ids_modelo)
    ).astype(int)

    if variable not in referencia.columns:

        print(variable, "| No disponible")

        validacion_muestras.append({
            "variable": variable,
            "discordancias": np.nan
        })

        continue

    flag_stata = (
        referencia[variable].fillna(0).to_numpy()
    )

    discrepancias = int(
        np.sum(
            flag_python.to_numpy() != flag_stata
        )
    )

    validacion_muestras.append({
        "variable": variable,
        "discordancias": discrepancias
    })

    print(
        nombre,
        "| Egresos:", len(ids_modelo),
        "| Discordancias:", discrepancias
    )

    if discrepancias:
        raise ValueError(
            f"Muestra discordante: {nombre}"
        )


# ============================================================
# 10. COEFICIENTES, OR E INTERVALOS
# ============================================================

z95 = norm.ppf(0.975)

resultados = []

validacion = []

for nombre, modelo in modelos.items():

    beta = modelo["beta"]
    V = modelo["V"]
    X = modelo["X"]

    se = np.sqrt(np.diag(V))

    print("\n" + "=" * 60)
    print("MODELO:", nombre)
    print("=" * 60)

    print("Egresos:", len(X))

    print(
        "Log-verosimilitud:",
        modelo["ajuste"].llf
    )

    ll_ref, or_ref = referencias[nombre]

    ll_ok = np.isclose(
        modelo["ajuste"].llf,
        ll_ref,
        atol=0.0002,
        rtol=0
    )

    for j, variable in enumerate(X.columns):

        OR = np.exp(beta[j])

        se_OR = OR * se[j]

        inferior = np.exp(beta[j] - z95 * se[j])

        superior = np.exp(beta[j] + z95 * se[j])

        p = 2 * norm.sf(
            abs(beta[j] / se[j])
        )

        fila = {
            "modelo": nombre,
            "variable": variable,
            "n": len(X),
            "clusters": modelo["clusters"],
            "coeficiente": beta[j],
            "se_coeficiente": se[j],
            "OR": OR,
            "se_OR": se_OR,
            "IC95_inferior": inferior,
            "IC95_superior": superior,
            "p_value": p,
            "log_likelihood": modelo["ajuste"].llf
        }

        resultados.append(fila)

        if variable.startswith("patron_"):

            categoria = int(
                variable.split("_")[1]
            )

            referencia_OR, referencia_SE = (
                or_ref[categoria]
            )

            validacion.append({

                "modelo": nombre,

                "categoria": categoria,

                "OR_python": OR,

                "OR_stata": referencia_OR,

                "se_python": se_OR,

                "se_stata": referencia_SE,

                "OR_concordante": np.isclose(
                    OR,
                    referencia_OR,
                    atol=2e-6,
                    rtol=1e-5
                ),

                "se_concordante": np.isclose(
                    se_OR,
                    referencia_SE,
                    atol=2e-6,
                    rtol=1e-5
                ),

                "loglik_concordante": ll_ok

            })

            print(
                f"{variable}: "
                f"OR={OR:.6f} "
                f"IC95%={inferior:.6f}-{superior:.6f} "
                f"p={p:.6f}"
            )


resultados = pd.DataFrame(resultados)

validacion = pd.DataFrame(validacion)

print("\n" + "=" * 60)
print("VALIDACION CRUZADA DE MODELOS")
print("=" * 60)

print(validacion.to_string(index=False))


# ============================================================
# 11. PROBABILIDADES ESTANDARIZADAS
# ============================================================

def calcular_margen(modelo, categoria):

    datos = modelo["datos"].copy()

    variable = modelo["variable_patron"]

    datos[variable] = categoria

    X_cf = construir_X(
        datos,
        variable,
        modelo["nivel"],
        modelo["categorias"]
    ).to_numpy()

    probabilidades = expit(
        X_cf @ modelo["beta"]
    )

    riesgo = probabilidades.mean()

    gradiente = (
        X_cf
        * (
            probabilidades
            * (1 - probabilidades)
        )[:, None]
    ).mean(axis=0)

    varianza = (
        gradiente
        @ modelo["V"]
        @ gradiente
    )

    se = np.sqrt(max(varianza, 0))

    return riesgo, se, gradiente


# Referencias: probabilidad y SE del registro Stata

margenes_stata = {

    "a3": {
        2: (0.0709353, 0.0077089),
        3: (0.0569702, 0.0097593),
        4: (0.0849644, 0.0150358)
    },

    "b3": {
        2: (0.0721962, 0.0082403),
        3: (0.0540634, 0.0098694)
    },

    "alt_a3": {
        2: (0.0550991, 0.0069633),
        3: (0.0923814, 0.0145345),
        4: (0.0830527, 0.0173058)
    },

    "alt_b3": {
        2: (0.0546117, 0.0070775),
        3: (0.0874031, 0.0142634)
    }

}

rd_stata = {

    ("a3", 3): (-0.0139650, 0.0108013),

    ("a3", 4): (0.0140291, 0.0158272),

    ("b3", 3): (-0.0181328, 0.0111891),

    ("alt_a3", 3): (0.0372823, 0.0152741),

    ("alt_a3", 4): (0.0279535, 0.0182462),

    ("alt_b3", 3): (0.0327914, 0.0147300)

}

rr_stata = {
    "b3": (0.7488403, 0.1422319),
    "alt_b3": (1.600447, 0.3026781)
}

margenes = []

contrastes = []

validacion_margenes = []

validacion_contrastes = []


# ============================================================
# 12. MARGENES Y CONTRASTES ESTANDARIZADOS
# ============================================================

for nombre in [
    "a3",
    "b3",
    "alt_a3",
    "alt_b3"
]:

    modelo = modelos[nombre]

    V = modelo["V"]

    estimaciones = {}

    for categoria in modelo["categorias"]:

        riesgo, se, gradiente = calcular_margen(
            modelo,
            categoria
        )

        estimaciones[categoria] = (
            riesgo,
            se,
            gradiente
        )

        margenes.append({

            "modelo": nombre,

            "patron": categoria,

            "probabilidad": riesgo,

            "se": se,

            "IC95_inferior": riesgo - z95 * se,

            "IC95_superior": riesgo + z95 * se

        })

        riesgo_ref, se_ref = (
            margenes_stata[nombre][categoria]
        )

        validacion_margenes.append({

            "modelo": nombre,

            "patron": categoria,

            "riesgo_python": riesgo,

            "riesgo_stata": riesgo_ref,

            "se_python": se,

            "se_stata": se_ref,

            "concordante": (
                np.isclose(
                    riesgo,
                    riesgo_ref,
                    atol=2e-7,
                    rtol=1e-5
                )
                and
                np.isclose(
                    se,
                    se_ref,
                    atol=2e-7,
                    rtol=1e-5
                )
            )
        })

    riesgo_base, _, grad_base = estimaciones[2]

    for categoria in modelo["categorias"]:

        if categoria == 2:
            continue

        riesgo, _, gradiente = estimaciones[categoria]

        RD = riesgo - riesgo_base

        grad_RD = gradiente - grad_base

        se_RD = np.sqrt(
            max(grad_RD @ V @ grad_RD, 0)
        )

        RR = riesgo / riesgo_base

        grad_logRR = (
            gradiente / riesgo
            - grad_base / riesgo_base
        )

        se_logRR = np.sqrt(
            max(
                grad_logRR @ V @ grad_logRR,
                0
            )
        )

        contrastes.append({

            "modelo": nombre,

            "patron": categoria,

            "referencia": 2,

            "RD": RD,

            "se_RD": se_RD,

            "RD_IC95_inferior": RD - z95 * se_RD,

            "RD_IC95_superior": RD + z95 * se_RD,

            "RD_p": 2 * norm.sf(
                abs(RD / se_RD)
            ),

            "RR": RR,

            "se_RR": RR * se_logRR,

            "RR_IC95_inferior": np.exp(
                np.log(RR) - z95 * se_logRR
            ),

            "RR_IC95_superior": np.exp(
                np.log(RR) + z95 * se_logRR
            ),

            "RR_p": 2 * norm.sf(
                abs(np.log(RR) / se_logRR)
            )

        })

        rd_ref, se_ref = rd_stata[
            (nombre, categoria)
        ]

        validacion_contrastes.append({

            "modelo": nombre,

            "patron": categoria,

            "medida": "RD",

            "python": RD,

            "stata": rd_ref,

            "se_python": se_RD,

            "se_stata": se_ref,

            "concordante": (
                np.isclose(
                    RD,
                    rd_ref,
                    atol=2e-7,
                    rtol=1e-5
                )
                and
                np.isclose(
                    se_RD,
                    se_ref,
                    atol=2e-7,
                    rtol=1e-5
                )
            )

        })

        if nombre in rr_stata and categoria == 3:

            rr_ref, se_ref = rr_stata[nombre]

            validacion_contrastes.append({

                "modelo": nombre,

                "patron": categoria,

                "medida": "RR",

                "python": RR,

                "stata": rr_ref,

                "se_python": RR * se_logRR,

                "se_stata": se_ref,

                "concordante": (
                    np.isclose(
                        RR,
                        rr_ref,
                        atol=2e-6,
                        rtol=1e-5
                    )
                    and
                    np.isclose(
                        RR * se_logRR,
                        se_ref,
                        atol=2e-6,
                        rtol=1e-5
                    )
                )

            })


margenes = pd.DataFrame(margenes)

contrastes = pd.DataFrame(contrastes)

validacion_margenes = pd.DataFrame(
    validacion_margenes
)

validacion_contrastes = pd.DataFrame(
    validacion_contrastes
)

print("\n" + "=" * 60)
print("PROBABILIDADES ESTANDARIZADAS")
print("=" * 60)

print(margenes.to_string(index=False))

print("\n" + "=" * 60)
print("DIFERENCIAS Y RAZONES DE RIESGO")
print("=" * 60)

print(contrastes.to_string(index=False))

print("\n" + "=" * 60)
print("VALIDACION DE MARGENES")
print("=" * 60)

print(validacion_margenes.to_string(index=False))

print("\n" + "=" * 60)
print("VALIDACION DE CONTRASTES")
print("=" * 60)

print(validacion_contrastes.to_string(index=False))


# ============================================================
# 13. PRUEBAS DE WALD Y COMPARACION DIRECTA
# ============================================================

pruebas = []

referencias_wald = {
    "a3": (3.21, 0.2007),
    "alt_a3": (8.05, 0.0179)
}

referencias_directas = {
    "a3": (1.574989, 0.4059441),
    "alt_a3": (0.8834147, 0.2449838)
}

print("\n" + "=" * 60)
print("PRUEBAS DE WALD Y COMPARACIONES DIRECTAS")
print("=" * 60)

for nombre in ["a3", "alt_a3"]:

    modelo = modelos[nombre]

    beta = modelo["beta"]

    V = modelo["V"]

    nombres = list(modelo["X"].columns)

    i3 = nombres.index("patron_3")
    i4 = nombres.index("patron_4")

    indices = [i3, i4]

    b = beta[indices]

    subV = V[np.ix_(indices, indices)]

    wald = float(
        b @ np.linalg.solve(subV, b)
    )

    p_wald = chi2.sf(wald, 2)

    wald_ref, p_ref = referencias_wald[nombre]

    pruebas.append({

        "modelo": nombre,

        "prueba": "Wald global",

        "estimacion": wald,

        "referencia_stata": wald_ref,

        "p_value": p_wald,

        "concordante": (
            abs(wald - wald_ref) <= 0.0051
            and abs(p_wald - p_ref) <= 0.000051
        )

    })

    L = np.zeros(len(beta))

    L[i4] = 1

    L[i3] = -1

    contraste = L @ beta

    se = np.sqrt(L @ V @ L)

    OR = np.exp(contraste)

    se_OR = OR * se

    OR_ref, se_ref = referencias_directas[nombre]

    pruebas.append({

        "modelo": nombre,

        "prueba": "OR patron 4 vs patron 3",

        "estimacion": OR,

        "referencia_stata": OR_ref,

        "se_OR": se_OR,

        "se_OR_stata": se_ref,

        "IC95_inferior": np.exp(
            contraste - z95 * se
        ),

        "IC95_superior": np.exp(
            contraste + z95 * se
        ),

        "p_value": 2 * norm.sf(
            abs(contraste / se)
        ),

        "concordante": (
            np.isclose(
                OR,
                OR_ref,
                atol=2e-6,
                rtol=1e-5
            )
            and
            np.isclose(
                se_OR,
                se_ref,
                atol=2e-6,
                rtol=1e-5
            )
        )

    })

pruebas = pd.DataFrame(pruebas)

print(pruebas.to_string(index=False))


# ============================================================
# 14. EXPORTACION
# ============================================================

validacion_muestras = pd.DataFrame(
    validacion_muestras
)

archivos_salida = {

    "F20_mortalidad_patrones_modelos_python.csv":
        resultados,

    "F20_mortalidad_patrones_validacion_python.csv":
        validacion,

    "F20_mortalidad_patrones_margins_python.csv":
        margenes,

    "F20_mortalidad_patrones_contrastes_python.csv":
        contrastes,

    "F20_patrones_validacion_margins_python.csv":
        validacion_margenes,

    "F20_patrones_validacion_contrastes_python.csv":
        validacion_contrastes,

    "F20_patrones_pruebas_python.csv":
        pruebas,

    "F20_patrones_validacion_muestras_python.csv":
        validacion_muestras

}

for nombre, tabla in archivos_salida.items():

    tabla.to_csv(
        destino / nombre,
        index=False,
        encoding="utf-8"
    )


# ============================================================
# 15. ESTADO FINAL
# ============================================================

muestras_ok = (
    validacion_muestras["discordancias"]
    .eq(0)
    .all()
)

modelos_ok = validacion[[
    "OR_concordante",
    "se_concordante",
    "loglik_concordante"
]].to_numpy().all()

margenes_ok = (
    validacion_margenes["concordante"].all()
)

contrastes_ok = (
    validacion_contrastes["concordante"].all()
)

pruebas_ok = pruebas["concordante"].all()

print("\n" + "=" * 60)
print("ESTADO FINAL DE VALIDACION")
print("=" * 60)

print("Muestras concordantes:", muestras_ok)

print("Modelos concordantes:", modelos_ok)

print("Margenes concordantes:", margenes_ok)

print("Contrastes concordantes:", contrastes_ok)

print("Pruebas concordantes:", pruebas_ok)

print("Modelos estimados:", len(modelos))

print("Archivos generados:", len(archivos_salida))

print(
    "Tiempo:",
    round(perf_counter() - inicio, 2),
    "segundos"
)

if not all([
    muestras_ok,
    modelos_ok,
    margenes_ok,
    contrastes_ok,
    pruebas_ok
]):

    raise ValueError(
        "Existen resultados pendientes de validacion"
    )

print("\nMODELOS DE MORTALIDAD POR PATRONES VALIDADOS")
