from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
import time
from pathlib import Path
import pandas as pd

# ============================================================
# 08. CONSTRUCCION DE MULTIMORBILIDAD FISICA
# SAEH Mexico, 2008-2024
# ============================================================

# 1. Rutas

root = F20_ROOT
destino = F20_OUTPUT

archivo_diccionario = (
    root / "construcción del diccionario"
    / "F20_diccionario_mm_v2.dta"
)

archivo_referencia = (
    root / "construcción del diccionario"
    / "F20_multimorbilidad_auditada_v1.dta"
)

archivo_diagnosticos = (
    destino / "F20_diagnosticos_unicos_python.csv"
)

archivo_egresos = destino / "F20_Egresos_python.csv"

salida = destino / "F20_multimorbilidad_python.csv"

salida_diccionario = (
    destino / "F20_diccionario_mm_v2_python.csv"
)

inicio = time.time()

# 2. Lectura del diccionario original

diccionario = pd.read_stata(
    archivo_diccionario,
    convert_categoricals=False,
    convert_dates=False
)

diccionario["codigo"] = (
    diccionario["codigo"]
    .astype("string")
    .str.strip()
    .str.upper()
)

variables_mm = [
    variable
    for variable in diccionario.columns
    if variable.startswith("mm_")
]

# 3. Auditoria del diccionario

if len(variables_mm) != 34:

    raise ValueError(
        "El diccionario no contiene 34 indicadores"
    )

if diccionario["codigo"].duplicated().any():

    raise ValueError(
        "Existen codigos duplicados en el diccionario"
    )

if diccionario[variables_mm].isna().any().any():

    raise ValueError(
        "Existen indicadores con valores ausentes"
    )

if not diccionario[variables_mm].isin([0, 1]).all().all():

    raise ValueError(
        "Existen indicadores no binarios"
    )

# Verificacion del numero de grupos por codigo

suma_grupos = diccionario[variables_mm].sum(axis=1)

if not suma_grupos.eq(
    diccionario["n_grupos_codigo_v3"]
).all():

    raise ValueError(
        "Discordancia en el numero de grupos por codigo"
    )

print("=" * 60)
print("AUDITORIA DEL DICCIONARIO CLINICO")
print("=" * 60)

print("Codigos:", len(diccionario))
print("Indicadores:", len(variables_mm))

print(
    "Codigos asociados a alguna enfermedad:",
    int((suma_grupos > 0).sum())
)

print(
    "Codigos asociados a varias enfermedades:",
    int((suma_grupos > 1).sum())
)

diccionario.to_csv(
    salida_diccionario,
    index=False,
    encoding="utf-8"
)

# 4. Lectura de diagnosticos longitudinales

diagnosticos = pd.read_csv(
    archivo_diagnosticos,
    dtype={
        "id_insp": "string",
        "diagnostico": "string"
    }
)

diagnosticos["diagnostico"] = (
    diagnosticos["diagnostico"]
    .str.strip()
    .str.upper()
)

if diagnosticos.duplicated(
    ["id_insp", "diagnostico"]
).any():

    raise ValueError(
        "Existen diagnosticos duplicados por egreso"
    )

# 5. Concordancia de frecuencias diagnosticas

frecuencia_python = (
    diagnosticos["diagnostico"]
    .value_counts()
)

frecuencia_stata = (
    diccionario
    .set_index("codigo")["n_egresos"]
)

if set(frecuencia_python.index) != set(
    frecuencia_stata.index
):

    raise ValueError(
        "Los inventarios diagnosticos no coinciden"
    )

discordancias_frecuencia = (
    frecuencia_python.reindex(
        frecuencia_stata.index
    ) != frecuencia_stata
).sum()

print("\nVALIDACION DEL INVENTARIO DIAGNOSTICO")
print("=" * 60)

print(
    "Codigos con frecuencias discordantes:",
    discordancias_frecuencia
)

if discordancias_frecuencia > 0:

    raise ValueError(
        "Existen frecuencias diagnosticas discordantes"
    )

# 6. Vinculacion con el diccionario

integrada = diagnosticos.merge(
    diccionario[["codigo"] + variables_mm],
    left_on="diagnostico",
    right_on="codigo",
    how="left",
    validate="many_to_one",
    indicator=True
)

no_vinculados = (
    integrada["_merge"] != "both"
).sum()

print("\nVINCULACION DIAGNOSTICA")
print("=" * 60)

print("Registros longitudinales:", len(integrada))
print("Registros no vinculados:", no_vinculados)

if no_vinculados > 0:

    raise ValueError(
        "Existen diagnosticos sin clasificacion clinica"
    )

# 7. Consolidacion de enfermedades por egreso

multimorbilidad = (
    integrada
    .groupby("id_insp", sort=False)[variables_mm]
    .max()
    .reset_index()
)

multimorbilidad[variables_mm] = (
    multimorbilidad[variables_mm].astype("int8")
)

# 8. Construccion de indicadores de carga

multimorbilidad["n_enfermedades_fisicas"] = (
    multimorbilidad[variables_mm]
    .sum(axis=1)
    .astype("int8")
)

multimorbilidad["multimorb_fisica"] = (
    multimorbilidad["n_enfermedades_fisicas"] >= 2
).astype("int8")

multimorbilidad["carga_mm"] = (
    multimorbilidad["n_enfermedades_fisicas"]
    .clip(upper=2)
    .astype("int8")
)

# 9. Recuperacion de año y posicion F20

egresos = pd.read_csv(
    archivo_egresos,
    usecols=[
        "id_insp",
        "anio_base",
        "posicion_f20"
    ],
    dtype={"id_insp": "string"}
)

multimorbilidad = egresos.merge(
    multimorbilidad,
    on="id_insp",
    how="left",
    validate="one_to_one",
    indicator=True
)

if not multimorbilidad["_merge"].eq("both").all():

    raise ValueError(
        "Existen egresos sin indicadores clinicos"
    )

multimorbilidad = multimorbilidad.drop(
    columns="_merge"
)

# 10. Resultados

print("\nMULTIMORBILIDAD FISICA POR EGRESO")
print("=" * 60)

print("Egresos:", len(multimorbilidad))

print("\nDISTRIBUCION DEL NUMERO DE ENFERMEDADES")

print(
    multimorbilidad["n_enfermedades_fisicas"]
    .value_counts()
    .sort_index()
    .to_string()
)

print("\nCARGA DE MULTIMORBILIDAD")

print(
    multimorbilidad["carga_mm"]
    .value_counts()
    .sort_index()
    .to_string()
)

print("\nPREVALENCIA DE MULTIMORBILIDAD FISICA")

n_mm = int(
    multimorbilidad["multimorb_fisica"].sum()
)

print("Egresos con multimorbilidad:", n_mm)

print(
    f"Prevalencia: "
    f"{100 * n_mm / len(multimorbilidad):.4f}%"
)

# 11. Frecuencias de las 34 enfermedades

print("\nFRECUENCIA DE ENFERMEDADES FISICAS")
print("=" * 60)

frecuencias = (
    multimorbilidad[variables_mm]
    .sum()
    .sort_values(ascending=False)
)

for variable, frecuencia in frecuencias.items():

    porcentaje = (
        100 * frecuencia / len(multimorbilidad)
    )

    print(
        f"{variable}: {frecuencia:,} "
        f"({porcentaje:.4f}%)"
    )

# 12. Distribucion por posicion F20

print("\nCARGA FISICA SEGUN POSICION F20")

print(
    pd.crosstab(
        multimorbilidad["posicion_f20"],
        multimorbilidad["carga_mm"],
        margins=True
    )
)

# 13. Exportacion

multimorbilidad.to_csv(
    salida,
    index=False,
    encoding="utf-8"
)

# 14. Validacion cruzada con Stata

print("\nVALIDACION CRUZADA PYTHON-STATA")
print("=" * 60)

if archivo_referencia.is_file():

    referencia = pd.read_stata(
        archivo_referencia,
        convert_categoricals=False,
        convert_dates=False
    )

    print("Observaciones Stata:", len(referencia))
    print("Observaciones Python:", len(multimorbilidad))

    variables_comparacion = variables_mm + [
        "n_enfermedades_fisicas",
        "multimorb_fisica",
        "carga_mm"
    ]

    disponibles = [
        variable
        for variable in variables_comparacion
        if variable in referencia.columns
    ]

    faltantes = [
        variable
        for variable in variables_comparacion
        if variable not in referencia.columns
    ]

    print("Indicadores comparables:", len(disponibles))
    print("Indicadores no disponibles:", faltantes)

    if "id_insp" not in referencia.columns:

        print("Referencia sin identificador id_insp")

    elif not referencia["id_insp"].map(
        lambda x: isinstance(x, str)
    ).all():

        print(
            "El identificador Stata requiere "
            "una auditoria adicional de formato"
        )

    else:

        referencia["id_insp"] = (
            referencia["id_insp"]
            .astype("string")
            .str.strip()
        )

        if referencia["id_insp"].duplicated().any():

            print(
                "Referencia Stata con identificadores "
                "duplicados. Comparacion pendiente."
            )

        else:

            comparacion = multimorbilidad[
                ["id_insp"] + disponibles
            ].merge(
                referencia[
                    ["id_insp"] + disponibles
                ],
                on="id_insp",
                how="inner",
                suffixes=("_python", "_stata"),
                validate="one_to_one"
            )

            print(
                "Egresos comparables:",
                len(comparacion)
            )

            print(
                "Egresos exclusivos de Python:",
                len(multimorbilidad) - len(comparacion)
            )

            print(
                "Egresos exclusivos de Stata:",
                len(referencia) - len(comparacion)
            )

            for variable in disponibles:

                concordancia = (
                    comparacion[variable + "_python"]
                    .eq(
                        comparacion[
                            variable + "_stata"
                        ]
                    )
                    .fillna(False)
                )

                discordancias = (
                    ~concordancia
                ).sum()

                print(
                    variable,
                    "| Discordancias:",
                    discordancias
                )

else:

    print(
        "Referencia Stata no encontrada. "
        "Validacion cruzada pendiente."
    )

# 15. Finalizacion

print("\nPROCESAMIENTO FINALIZADO")
print("=" * 60)

print(f"Tiempo: {time.time() - inicio:.2f} segundos")
print("Archivo generado:", salida)
print("Diccionario exportado:", salida_diccionario)
