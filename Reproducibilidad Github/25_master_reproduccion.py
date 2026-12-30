"""
Reproducibility master script.

Physical multimorbidity and in-hospital mortality
among hospitalizations with schizophrenia in Mexico,
2008-2024.
"""

from pathlib import Path
from datetime import datetime
import ast
import csv
import hashlib
import os
import re
import shutil
import subprocess
import sys
import unicodedata


# ============================================================
# 1. CONFIGURACION GENERAL
# ============================================================

MODO = os.environ.get("F20_MODE", "auditoria").lower()

HERE = Path(__file__).resolve().parent

EN_PAQUETE = (
    HERE / "scripts" / "f20_config.py"
).is_file()

ROOT = Path(
    os.environ.get(
        "F20_ROOT",
        str(
            HERE.parent
            if EN_PAQUETE
            else Path.home()
            / "Documents"
            / "INSP bases de datos"
        )
    )
).expanduser().resolve()

ORIGINALES = Path(os.environ.get("F20_SCRIPTS_DIR", str(HERE))).expanduser().resolve()

SELLO = datetime.now().strftime("%Y%m%d_%H%M%S_%f")

if MODO not in [
    "preparar",
    "auditoria",
    "completo"
]:

    raise ValueError(
        "Modo incorrecto: preparar, auditoria o completo"
    )

if not ROOT.is_dir():
    raise FileNotFoundError(ROOT)

print("=" * 60)
print("F20 REPRODUCIBILITY MASTER")
print("=" * 60)

print("Modo:", MODO)
print("Raiz:", ROOT)
print("Python:", sys.version)


# ============================================================
# 2. ORDEN DE EJECUCION
# ============================================================

NOMBRES = [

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


# ============================================================
# 3. FUNCIONES GENERALES
# ============================================================

def huella(ruta):

    h = hashlib.sha256()

    with ruta.open("rb") as f:

        for bloque in iter(
            lambda: f.read(1024 * 1024),
            b""
        ):
            h.update(bloque)

    return h.hexdigest()


def localizar_scripts(directorio):

    existentes = {

        unicodedata.normalize("NFC", p.name): p

        for p in directorio.glob("*.py")
    }

    rutas = []

    for nombre in NOMBRES:

        clave = unicodedata.normalize(
            "NFC",
            nombre
        )

        if clave not in existentes:

            raise FileNotFoundError(
                f"Script faltante: {nombre}"
            )

        rutas.append(existentes[clave])

    return rutas


# ============================================================
# 4. CONVERSION SEGURA DE RUTAS
# ============================================================

# Solo se modifican expresiones de rutas.
# Los scripts originales se conservan intactos.

def convertir_rutas(texto, nombre):

    arbol = ast.parse(texto)

    lineas = texto.encode("utf-8").splitlines(
        keepends=True
    )

    offsets = [0]

    for linea in lineas:
        offsets.append(offsets[-1] + len(linea))

    cambios = []

    # Identificar rutas fuente conocidas sin publicar el nombre de
    # usuario ni otros datos de la cuenta local.
    documentos = Path.home() / "Documents"
    raices = {str(ROOT), str(documentos / "INSP bases de datos"),
              "~/Documents/INSP bases de datos"}
    carpetas_scripts = {str(ORIGINALES), str(documentos), "~/Documents"}

    for nodo in ast.walk(arbol):
        if isinstance(nodo, ast.Constant) and isinstance(nodo.value, str):
            anterior = re.match(r"^(/Users/[^/]+/Documents)(?:/|$)", nodo.value)
            if anterior:
                doc = anterior.group(1)
                carpetas_scripts.add(doc)
                raices.add(doc + "/INSP bases de datos")

    rutas_absolutas = [
        *((r + "/reproduccion_python", "F20_OUTPUT") for r in raices),
        *((r, "F20_ROOT") for r in raices),
        *((d, "F20_SCRIPTS") for d in carpetas_scripts),
    ]
    rutas_absolutas.sort(key=lambda par: -len(par[0]))

    padres = {id(hijo): padre for padre in ast.walk(arbol)
              for hijo in ast.iter_child_nodes(padre)}

    for nodo in ast.walk(arbol):

        reemplazo = None

        if (
            isinstance(nodo, ast.BinOp)
            and isinstance(nodo.op, ast.Div)
            and isinstance(nodo.right, ast.Constant)
        ):

            valor = nodo.right.value

            if valor == "INSP bases de datos":

                reemplazo = "F20_ROOT"

            elif valor == "reproduccion_python":

                reemplazo = "F20_OUTPUT"

            elif valor == "Documents":

                izquierda = ast.unparse(nodo.left)

                if (
                    ".home()" in izquierda
                    or "expanduser" in izquierda
                ):

                    reemplazo = "F20_SCRIPTS"

        elif isinstance(nodo, ast.Call):

            funcion = ast.unparse(nodo.func)

            if (
                funcion.endswith(".joinpath")
                or funcion == "os.path.join"
            ):

                for i in range(len(nodo.args) - 1, -1, -1):

                    argumento = nodo.args[i]

                    if not isinstance(
                        argumento,
                        ast.Constant
                    ):
                        continue

                    valor = argumento.value

                    if valor == "INSP bases de datos":
                        variable = "F20_ROOT"

                    elif valor == "reproduccion_python":
                        variable = "F20_OUTPUT"

                    elif valor == "Documents" and (
                        ".home()" in ast.unparse(nodo)
                        or "expanduser" in ast.unparse(nodo)
                    ):
                        variable = "F20_SCRIPTS"

                    else:
                        continue

                    restantes = nodo.args[i + 1:]

                    if restantes:

                        argumentos = ", ".join(
                            ast.unparse(x)
                            for x in restantes
                        )

                        reemplazo = (
                            f"{variable}.joinpath("
                            f"{argumentos})"
                        )

                    else:

                        reemplazo = variable

                    if funcion == "os.path.join":

                        reemplazo = (
                            f"str({reemplazo})"
                        )

                    break

        elif (
            isinstance(nodo, ast.Constant)
            and isinstance(nodo.value, str)
        ):

            if isinstance(padres.get(id(nodo)), ast.JoinedStr):
                continue

            valor = nodo.value

            for prefijo, variable in rutas_absolutas:

                if valor == prefijo:

                    reemplazo = f"str({variable})"
                    break

                if valor.startswith(prefijo + "/"):

                    resto = valor[len(prefijo) + 1:]

                    reemplazo = (
                        f"str({variable} / {resto!r})"
                    )

                    break

        if reemplazo is not None:

            inicio = (
                offsets[nodo.lineno - 1]
                + nodo.col_offset
            )

            final = (
                offsets[nodo.end_lineno - 1]
                + nodo.end_col_offset
            )

            cambios.append(
                (inicio, final, reemplazo)
            )

    # Evitar reemplazos superpuestos de expresiones anidadas.

    cambios.sort(
        key=lambda x: (x[0], -x[1])
    )

    seleccionados = []
    ultimo_final = -1

    for inicio, final, reemplazo in cambios:

        if inicio >= ultimo_final:

            seleccionados.append(
                (inicio, final, reemplazo)
            )

            ultimo_final = final

    contenido = texto.encode("utf-8")

    for inicio, final, reemplazo in reversed(
        seleccionados
    ):

        contenido = (
            contenido[:inicio]
            + reemplazo.encode("utf-8")
            + contenido[final:]
        )

    texto_nuevo = contenido.decode("utf-8")

    arbol_nuevo = ast.parse(texto_nuevo)

    # Comprobar que no quedaron rutas personales
    # o expresiones de salida sin parametrizar.

    residuos = []

    for nodo in ast.walk(arbol_nuevo):

        if not (
            isinstance(nodo, ast.Constant)
            and isinstance(nodo.value, str)
        ):
            continue

        valor = nodo.value

        if (
            re.search(r"/Users/[^/]+/Documents(?:/|$)", valor) is not None
            or "~/Documents/INSP bases de datos" in valor
            or str(ROOT) + "/" in valor
            or valor == str(ROOT)
            or valor == "INSP bases de datos"
            or valor == "reproduccion_python"
        ):

            residuos.append(
                (nodo.lineno, valor)
            )

    if residuos:

        raise ValueError(
            f"Rutas pendientes en {nombre}: {residuos}"
        )

    # Insertar importacion sin alterar docstrings
    # ni importaciones futuras.

    lineas_nuevas = texto_nuevo.splitlines(
        keepends=True
    )

    cuerpo = arbol_nuevo.body

    posicion = (
        cuerpo[0].lineno - 1
        if cuerpo
        else 0
    )

    for i, nodo in enumerate(cuerpo):

        es_docstring = (
            i == 0
            and isinstance(nodo, ast.Expr)
            and isinstance(nodo.value, ast.Constant)
            and isinstance(nodo.value.value, str)
        )

        es_future = (
            isinstance(nodo, ast.ImportFrom)
            and nodo.module == "__future__"
        )

        if es_docstring or es_future:

            posicion = nodo.end_lineno

        else:

            break

    lineas_nuevas.insert(
        posicion,

        "from f20_config import "
        "ROOT as F20_ROOT, "
        "OUTPUT as F20_OUTPUT, "
        "SCRIPTS as F20_SCRIPTS\n"
    )

    resultado = "".join(lineas_nuevas)

    # Verificacion de sintaxis sin ejecutar el script.

    compile(
        resultado,
        nombre,
        "exec"
    )

    return resultado, len(seleccionados)


# ============================================================
# 5. PREPARACION DEL PAQUETE PORTABLE
# ============================================================

if EN_PAQUETE:

    PAQUETE = HERE
    SCRIPTS = PAQUETE / "scripts"

    rutas = localizar_scripts(SCRIPTS)

else:

    rutas_originales = localizar_scripts(
        ORIGINALES
    )

    PAQUETE = ROOT / "codigo_reproducible_python"

    if PAQUETE.exists():

        PAQUETE = ROOT / (
            f"codigo_reproducible_python_{SELLO}"
        )

    # Revisar todos los scripts antes de crear el paquete.
    conversiones = []
    for nombre, original in zip(NOMBRES, rutas_originales):
        texto = original.read_text(encoding="utf-8-sig")
        try:
            nuevo_texto, n_cambios = convertir_rutas(texto, nombre)
        except (SyntaxError, ValueError) as exc:
            raise ValueError(
                f"No se pudo adaptar {nombre}. "
                "Se conservan los scripts originales; "
                "se requiere revisar esta ruta."
            ) from exc
        conversiones.append((nombre, original, nuevo_texto, n_cambios))

    SCRIPTS = PAQUETE / "scripts"

    SCRIPTS.mkdir(
        parents=True,
        exist_ok=False
    )

    print("\nPREPARACION DE SCRIPTS PORTABLES")

    config = """
from pathlib import Path
import os

ROOT = Path(os.environ["F20_ROOT"]).resolve()

OUTPUT = Path(os.environ["F20_OUTPUT"]).resolve()

SCRIPTS = Path(__file__).resolve().parent
"""

    (SCRIPTS / "f20_config.py").write_text(
        config,
        encoding="utf-8"
    )

    cambios_rutas = []

    for nombre, original, nuevo_texto, n_cambios in conversiones:

        nuevo = SCRIPTS / nombre

        nuevo.write_text(
            nuevo_texto,
            encoding="utf-8"
        )

        cambios_rutas.append({

            "script": nombre,

            "path_replacements": n_cambios,

            "original_sha256": huella(original),

            "portable_sha256": huella(nuevo)
        })

        print(
            "[OK]",
            nombre,
            "| Rutas adaptadas:",
            n_cambios
        )

    with (
        PAQUETE / "path_conversion_manifest.csv"
    ).open(
        "w",
        newline="",
        encoding="utf-8"
    ) as f:

        escritor = csv.DictWriter(
            f,
            fieldnames=list(
                cambios_rutas[0].keys()
            )
        )

        escritor.writeheader()
        escritor.writerows(cambios_rutas)

    shutil.copy2(
        Path(__file__).resolve(),
        PAQUETE / "25_master_reproduccion.py"
    )

    rutas = localizar_scripts(SCRIPTS)


# ============================================================
# 6. REQUIREMENTS
# ============================================================

requirements = """pandas==3.1.2
numpy==2.5.5
scipy==1.18.1
statsmodels==0.15.0
igraph==1.0.0
openpyxl==3.1.5
matplotlib==3.11.2
adjustText==1.4.0
"""

ruta_requirements = PAQUETE / "requirements.txt"

if not ruta_requirements.exists():

    ruta_requirements.write_text(
        requirements,
        encoding="utf-8"
    )


# ============================================================
# 7. README
# ============================================================

readme = """# Physical multimorbidity and in-hospital mortality
## Hospitalizations with schizophrenia in Mexico, 2008-2024

This package provides Python scripts to reproduce the analysis of
hospital discharge records from SAEH-SSA (Mexico, 2008-2024).

### Software

The locally validated analytical environment was Python 3.14.8 on macOS
27.3 (arm64). Install the pinned direct dependencies from requirements.txt:

    python3 -m pip install -r requirements.txt

The statistical reference implementation used Stata/SE 19.0 and R 4.5.1.
Stata and R are not invoked by this Python master script. Their archived
outputs are required by the individual scripts that perform cross-validation.

### Data and reference files

Provide a local data directory with the same relative file names and folder
structure as the original project. Set F20_ROOT to that directory.

The primary administrative sources and clinical inputs include:

- base_egresos2008_2024.csv
- Base_Saeh_afecciones_2008_2024/afecciones_2008_2024.csv
- construcción del diccionario/DIAGNOSTICOS_20240416.xlsx
- construcción del diccionario/F20_diccionario_mm_v2.dta
- Cooper_ADMISSION_2024/Cooper_2024.xlsx
- Cooper_ADMISSION_2024/Cooper_adaptado_v3.dta

Retain the original project directories and reference outputs used by the
scripts, including the archived Stata and R results, network sensitivity
tables and figure reference data. The original 34-condition dictionary and
the adapted ADMISSION mapping embody frozen clinical decisions; the Python
pipeline applies and validates them rather than independently deriving
their clinical definitions from the source CSVs alone.

The master does not distribute data, obtain missing files, or recreate
unavailable clinical decisions or reference results. Obtain the original
SAEH data from the INSP repository and arrange access to the required
clinical mappings and validation references with the study authors.
Do not upload record-level data or intermediate patient/discharge-level
files to a public repository without checking the relevant permissions.

### Audit existing results

From the package directory, run:

    F20_ROOT="/path/to/project-data" F20_MODE=auditoria python3 25_master_reproduccion.py

This verifies existing Python outputs in F20_ROOT/reproduccion_python by
running script 24 only. It refreshes the audit outputs and does not rerun
scripts 00-23. If needed, F20_OUTPUT can specify another existing results
directory.

### Full execution

    F20_ROOT="/path/to/project-data" F20_MODE=completo python3 25_master_reproduccion.py

The master runs scripts 00-24 in order, stops on errors, and writes to a new
timestamped output directory beneath F20_ROOT. An explicit F20_OUTPUT must
be a new or empty directory. It never overwrites an existing full analysis.
The raw CSV files are large; allow sufficient disk space and memory.

### Prepare code only

    F20_ROOT="/path/to/project-data" F20_MODE=preparar python3 25_master_reproduccion.py

When run beside the original scripts, the master creates portable copies
in a separate package. It preserves the original scripts and records the
SHA-256 hashes of the original and portable versions. When run within the
package, it verifies the presence and syntax of the portable scripts.
This operation does not perform statistical analyses.

### Execution order

The scripts in the scripts/ directory are executed in numeric order, from
00 to 24. The final script is the integrated audit. The master preserves
the separation of data extraction, diagnostic classification, eligibility,
network analysis, mortality models, sensitivity analyses, tables and figures.

### Validation and limitations

The original local Python runs reproduced the archived Stata/R benchmarks,
including the analytic cohort (91,794 hospitalizations), mortality events
(1,145), the main network (22 active nodes, 55 edges) and the compared model
estimates within the specified tolerances. The original integrated audit
reported 136 successful checks. These are historical local results, not
a guarantee of success on a new installation.

Stochastic Leiden repetitions can produce different coassignment
probabilities. In the original comparison, all pair stability classifications
agreed, but numerical coassignment agreement within the comparison tolerance
was 71.43%, with a maximum absolute difference of 0.02. The selected
partitions and reported network comparisons were concordant.

A full clean run of these portable copies must be checked independently
before claiming that the distributed package reproduces the entire analysis.
Reference files and frozen clinical mappings remain dependencies. The
existence of figures does not by itself establish visual identity.

Runtime logs and local validation reports are excluded from version control.
The results directories must remain separate from the public code repository.
"""

ruta_readme = PAQUETE / "README.md"
if not ruta_readme.exists():
    ruta_readme.write_text(readme, encoding="utf-8")


# ============================================================
# 8. PROTECCION DE DATOS Y REPORTES
# ============================================================

# Lista de exclusion conservadora: los datos originales y derivados
# no se copian al paquete. Los CSV no se publican por defecto.
gitignore = """# Data, private evidence and local outputs
data/
reproduccion_python*/
validacion_previa/
logs/
*.dta
*.dtas
*.ster
*.smcl
*.csv
*.xlsx
*.zip
*.rds
*.RData
*.rdata
*.parquet
*.pkl
*.pickle
*.pdf
*.png
*.svg
__pycache__/
*.py[cod]
.venv/
.DS_Store
.env
# The conversion manifest contains only script names and hashes.
!/path_conversion_manifest.csv
"""

ruta_gitignore = PAQUETE / ".gitignore"
if not ruta_gitignore.exists():
    ruta_gitignore.write_text(gitignore, encoding="utf-8")


# ============================================================
# 9. VALIDACION DE SINTAXIS Y MODO DE EJECUCION
# ============================================================

print("\nVERIFICACION DE SINTAXIS")

for ruta in [SCRIPTS / "f20_config.py", *rutas]:
    compile(ruta.read_text(encoding="utf-8-sig"), ruta.name, "exec")

print("[OK] Scripts portables:", len(rutas))
print("Paquete:", PAQUETE)

if MODO == "preparar":
    print("\nPAQUETE PREPARADO SIN EJECUTAR ANALISIS")
    print("Directorio:", PAQUETE)
    print("Pendiente: verificar el paquete con datos y referencias reales.")
    sys.exit(0)

salida_configurada = os.environ.get("F20_OUTPUT")

if salida_configurada:
    SALIDA = Path(salida_configurada).expanduser().resolve()
elif MODO == "auditoria":
    SALIDA = ROOT / "reproduccion_python"
else:
    SALIDA = ROOT / ("reproduccion_python_" + SELLO)

SALIDA = SALIDA.resolve()

# Evitar que la salida se confunda con los datos fuente o los scripts.
if SALIDA == ROOT or SALIDA == PAQUETE or SALIDA == SCRIPTS:
    raise ValueError("F20_OUTPUT debe ser un directorio separado.")

if SALIDA.is_relative_to(PAQUETE):
    raise ValueError("Los resultados deben permanecer fuera del paquete.")

if MODO == "auditoria":
    if not SALIDA.is_dir():
        raise FileNotFoundError(
            f"No existen resultados previos para auditar: {SALIDA}"
        )
    seleccion = [rutas[-1]]
else:
    if SALIDA.exists() and (
        not SALIDA.is_dir() or any(SALIDA.iterdir())
    ):
        raise FileExistsError(
            f"La salida completa no esta vacia: {SALIDA}. "
            "Utilice un directorio nuevo."
        )

    SALIDA.mkdir(parents=True, exist_ok=True)
    seleccion = rutas

logdir = PAQUETE / "logs" / SELLO
logdir.mkdir(parents=True, exist_ok=False)

# La auditoria refresca su informe. Guardar una copia previa de los
# tres archivos de auditoria conocidos, sin copiar bases de datos.
if MODO == "auditoria":
    respaldo = PAQUETE / "validacion_previa" / SELLO
    respaldo.mkdir(parents=True, exist_ok=False)
    for nombre in (
        "F20_auditoria_integral_python.csv",
        "F20_manifiesto_reproducibilidad.csv",
        "F20_software_python.csv",
    ):
        fuente = SALIDA / nombre
        if fuente.is_file():
            shutil.copy2(fuente, respaldo / nombre)

entorno = os.environ.copy()
entorno["F20_ROOT"] = str(ROOT)
entorno["F20_OUTPUT"] = str(SALIDA)
entorno["PYTHONIOENCODING"] = "utf-8"
entorno["MPLBACKEND"] = "Agg"

informe = SALIDA / "F20_auditoria_integral_python.csv"
mtime_previo = informe.stat().st_mtime_ns if informe.is_file() else None

print("\nEJECUCION")
print("Modo:", MODO)
print("Salida:", SALIDA)
print("Scripts que se ejecutaran:", len(seleccion))

for ruta in seleccion:
    print("\n" + "=" * 60)
    print("EJECUTANDO:", ruta.name, flush=True)

    registro = logdir / (ruta.stem + ".log")

    with registro.open("w", encoding="utf-8") as log:
        with subprocess.Popen(
            [sys.executable, "-u", str(ruta)],
            cwd=str(ROOT),
            env=entorno,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            encoding="utf-8",
            errors="replace",
            bufsize=1,
        ) as proceso:
            for linea in proceso.stdout:
                print(linea, end="", flush=True)
                log.write(linea)
                log.flush()

            codigo = proceso.wait()

    if codigo != 0:
        raise RuntimeError(
            f"{ruta.name} finalizo con codigo {codigo}. "
            f"Consulte el registro: {registro}"
        )

    print("[OK] Ejecucion:", ruta.name)


# ============================================================
# 10. VERIFICACION DEL INFORME FINAL
# ============================================================

if not informe.is_file():
    raise FileNotFoundError(f"No se genero el informe final: {informe}")

if mtime_previo is not None and informe.stat().st_mtime_ns == mtime_previo:
    raise RuntimeError("El informe de auditoria no fue actualizado.")

with informe.open(encoding="utf-8-sig", newline="") as archivo:
    lector = csv.DictReader(archivo)
    if not lector.fieldnames or "estado" not in lector.fieldnames:
        raise ValueError("El informe no contiene la columna estado.")
    filas = list(lector)

if not filas:
    raise ValueError("El informe final de auditoria esta vacio.")

no_ok = [
    fila for fila in filas
    if str(fila.get("estado", "")).strip().upper() != "OK"
]

# La versión original del script 24 contiene 136 comprobaciones.
# No se acepta un informe incompleto que omita parte de la auditoria.
print("\n" + "=" * 60)
print("RESULTADO DEL SCRIPT MAESTRO")
print("=" * 60)
print("Modo:", MODO)
print("Comprobaciones:", len(filas))
print("Comprobaciones OK:", len(filas) - len(no_ok))
print("Errores o pendientes:", len(no_ok))
print("Scripts ejecutados:", len(seleccion))
print("Informe:", informe)
print("Registros de ejecucion:", logdir)
print("Paquete de codigo:", PAQUETE)

if no_ok or len(filas) != 136:
    raise RuntimeError(
        "La auditoria no coincide con las 136 comprobaciones "
        "esperadas o contiene resultados pendientes."
    )

if MODO == "auditoria":
    print("\nAUDITORIA DE RESULTADOS EXISTENTES FINALIZADA")
    print("No se repitieron los analisis de los scripts 00-23.")
    print("La ejecucion completa del paquete aun debe comprobarse.")
else:
    print("\nFLUJO COMPLETO EJECUTADO Y AUDITORIA FINALIZADA")
    print("Verifique los artefactos y las limitaciones documentadas.")
