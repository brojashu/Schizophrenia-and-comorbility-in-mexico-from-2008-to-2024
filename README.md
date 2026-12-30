# Physical multimorbidity and in-hospital mortality among hospitalizations with schizophrenia in Mexico, 2008–2024

## 1. Overview

This repository provides the computational materials required to reproduce our study of physical multimorbidity networks and in-hospital mortality among hospitalizations with schizophrenia in Mexico between 2008 and 2024.

The original statistical analyses were conducted using Stata/SE 19.0 and R 4.5.1. A subsequent Python implementation was developed to reproduce the analytical workflow and assess the concordance of its results with the original statistical outputs.

The Python reproduction workflow comprises 25 sequential scripts, one master execution script, and a shared configuration file. Supplementary research materials include the clinical dictionaries, diagnostic mappings, computational inputs, and reference datasets derived from the original Stata and R analyses.

The unit of analysis is the hospital discharge rather than the individual patient.

## 2. Repository structure

The repository is organized into three principal components:

```text
README.md

python_reproduction/
    portable_workflow/
        25_master_reproduccion.py
        requirements.txt
        scripts/
            f20_config.py
            00_verificar_entorno.py
            ...
            24_auditoria_integral.py

Insumos para Python/
    construcción del diccionario/
    Cooper_ADMISSION_2024/
    elegibilidad y auditoría de la población analítica/
    epidemiología descriptiva y análisis de redes/
    sensibilidad de redes en R/
    patrones de multimorbilidad y mortalidad/
    Figures/
```

- `README.md`: instructions for obtaining the original data, preparing the computational environment, executing the analytical workflow, and verifying the results.
- `python_reproduction/`: Python source code and computational dependencies.
- `Insumos para Python/`: supplementary research files required for computation and validation, subject to applicable access conditions.

The Python workflow does not require Stata or R installations. Their archived outputs are used directly as supplementary computational inputs and reference datasets.

## 3. Original data sources

### 3.1. National hospital discharge databases

The primary data source is the Mexican Automated Hospital Discharge Subsystem (Subsistema Automatizado de Egresos Hospitalarios, SAEH-SSA), covering the period 2008–2024.

The databases are available through the Interactive Health Information Repository of the Mexican National Institute of Public Health (Instituto Nacional de Salud Pública, INSP).

- [SAEH data catalogue](https://riisp.insp.mx/nada/catalog/18)
- [SAEH microdata download](https://riisp.insp.mx/nada/index.php/catalog/18/get-microdata)

Two original CSV files are required:

| File | Records | Variables | Approximate size |
|---|---:|---:|---:|
| `base_egresos2008_2024.csv` | 44,844,719 | 53 | 10.3 GiB |
| `afecciones_2008_2024.csv` | 46,598,490 | 5 | 1.6 GiB |

The original databases were downloaded on December 18, 2026.

The following SHA-256 fingerprints identify the local source files used in the study:

**Hospital discharge database**

```text
15f4d0bb947412f2d139a2fa155d74fb85c481a1941b5f7606c23ecb95653510
```

**Secondary diagnosis database**

```text
7125e33554d4ced47059fa21b0be133a92c2f687b79b6a83db4e69335f442a15
```

Researchers may compare these fingerprints with those of their downloaded files to establish whether the same source versions are being used.

Differences in SHA-256 fingerprints may reflect changes in database versions, encoding, or file structure.

### 3.2. ICD-10 diagnostic catalogue

The diagnostic catalogue was obtained from the Mexican General Directorate of Health Information (Dirección General de Información en Salud, DGIS).

- [Official DGIS diagnostic catalogue](http://www.dgis.salud.gob.mx/contenidos/intercambio/diagnostico_gobmx.html)

The April 16, 2024 edition was used:

```text
DIAGNOSTICOS_20240416.xlsx
```

The original workbook contained 14,498 diagnostic records and 76 variables.

The catalogue was used to standardize ICD-10 diagnostic codes and support the construction of the study-specific physical multimorbidity dictionary.

### 3.3. ADMISSION multimorbidity classification

The alternative operational definition of multimorbidity was based on the classification developed by the ADMISSION research collaborative.

**Reference**

Cooper et al. (2024). Rising to the challenge of defining and operationalising multimorbidity in a UK hospital setting: the ADMISSION research collaborative. *European Geriatric Medicine*, 15, 853–860.

- [Original article](https://doi.org/10.1007/s41999-024-00953-8)
- [Original supplementary workbook](https://static-content.springer.com/esm/art%3A10.1007%2Fs41999-024-00953-8/MediaObjects/41999_2024_953_MOESM1_ESM.xlsx)

The supplementary workbook should be saved as:

```text
Cooper_2024.xlsx
```

The study-specific Mexican adaptation of the ADMISSION classification and its associated diagnostic mappings are part of the supplementary research materials.

## 4. Preparing the research data

Download or clone this repository and create a separate local working directory named `F20_data`.

Copy the contents of `Insumos para Python` into this directory, preserving the original folder structure, file names, accents, and file extensions.

Download the two original SAEH databases and place them in their corresponding locations.

The complete working directory should have the following structure:

```text
F20_data/

    base_egresos2008_2024.csv

    Base_Saeh_afecciones_2008_2024/
        afecciones_2008_2024.csv

    construcción del diccionario/
        DIAGNOSTICOS_20240416.xlsx
        F20_diccionario_mm_v2.dta
        F20_multimorbilidad_auditada_v1.dta

    Cooper_ADMISSION_2024/
        Cooper_2024.xlsx
        Cooper_original.dta
        Cooper_adaptado_v3.dta
        Cooper_mapeo_v3.dta
        Cooper_egresos_v3.dta
        Cooper_sensibilidad_v1.dta

    elegibilidad y auditoría de la población analítica/
        F20_auditoria_covariables_v1.dta

    epidemiología descriptiva y análisis de redes/
        F20_red_fisica_v1.dta

    sensibilidad de redes en R/
        F20_network_topology_sensitivity.csv
        F20_network_centrality_sensitivity.csv
        F20_network_communities_sensitivity.csv
        F20_leiden_threshold_sensitivity.csv
        F20_network_comparison_sensitivity.csv

    patrones de multimorbilidad y mortalidad/
        F20_patrones_leiden.dta
        F20_patrones_leiden_alt.dta

    Figures/
        Figure_S1_Coassignment_matrix.csv
        Figure_3_Network_coordinates.csv
        Figure_4_Panel_A_data.csv
        Figure_4_Panel_B_data.csv
        Figure_4_Panel_C_data.csv
```

The complete reproduction package requires 25 external files, comprising two original administrative databases and 23 supplementary research files.

Of these, 21 are required for the complete execution of the unmodified workflow, and four are recommended for reproducing all original reference comparisons.

The four complementary reference files are:

- `F20_multimorbilidad_auditada_v1.dta`
- `Figure_4_Panel_A_data.csv`
- `Figure_4_Panel_B_data.csv`
- `Figure_4_Panel_C_data.csv`

Researchers are encouraged to use all 25 files to reproduce the complete analytical and validation procedures.

If any supplementary files are not distributed through the repository, access should be arranged with the study authors under the applicable data access conditions.

Do not retain multiple copies of `F20_network_comparison_sensitivity.csv` or `Figure_S1_Coassignment_matrix.csv` within the working directory, as these files are located recursively by the analytical workflow.

## 5. Computational environment

The complete Python reproduction workflow was executed locally using the following computational environment:

| Component | Specification |
|---|---|
| Python | 3.14.8 |
| Operating system | macOS 27.3 |
| Architecture | ARM64 |
| Processor | Apple M4 |
| Unified memory | 16 GB |
| Available storage at execution | Approximately 44 GiB |
| Original statistical software | Stata/SE 19.0 |
| Original network analysis software | R 4.5.1 |

The Python dependencies are specified in `requirements.txt`.

| Package | Version |
|---|---|
| pandas | 3.1.2 |
| numpy | 2.5.5 |
| scipy | 1.18.1 |
| statsmodels | 0.15.0 |
| igraph | 1.0.0 |
| openpyxl | 3.1.5 |
| matplotlib | 3.11.2 |
| adjustText | 1.4.0 |

These versions correspond to the computational environment used during the locally validated execution.

Other operating systems, Python versions, and dependency builds have not been independently tested.

The available storage reported above describes the original computational environment rather than a formally established minimum storage requirement.

## 6. Installation

### Step 1. Clone the repository

```bash
git clone https://github.com/brojashu/Schizophrenia-and-comorbility-in-mexico-from-2008-to-2024.git
```

Navigate to the Python reproduction directory:

```bash
cd Schizophrenia-and-comorbility-in-mexico-from-2008-to-2024/python_reproduction/portable_workflow
```

### Step 2. Create a virtual environment

```bash
python3 -m venv .venv
```

### Step 3. Activate the virtual environment

For macOS and Linux:

```bash
source .venv/bin/activate
```

For Windows PowerShell:

```powershell
.venv\Scripts\Activate.ps1
```

### Step 4. Install the computational dependencies

```bash
python -m pip install -r requirements.txt
```

### Step 5. Verify the Python version

```bash
python --version
```

Python 3.14.8 corresponds to the locally validated computational environment.

## 7. Executing the complete analysis

The entire analytical workflow is controlled by the master script:

```text
25_master_reproduccion.py
```

Manual execution of the individual analytical scripts is not required.

### macOS and Linux

From the Python reproduction directory, execute:

```bash
F20_ROOT="/absolute/path/to/F20_data" \
F20_MODE=completo \
python 25_master_reproduccion.py
```

Replace `/absolute/path/to/F20_data` with the actual location of the research data directory prepared in Section 4.

### Windows PowerShell

```powershell
$env:F20_ROOT = "C:\path\to\F20_data"
$env:F20_MODE = "completo"
python 25_master_reproduccion.py
```

The master script automatically:

1. Verifies the presence and syntax of the analytical scripts.
2. Executes the 25 numbered scripts in their predefined sequence.
3. Creates a timestamped output directory.
4. Records individual execution logs.
5. Generates the analytical datasets, statistical estimates, tables, and figures.
6. Performs the integrated computational audit.
7. Reports the final validation status.

Execution terminates if an analytical script returns an error or if the final integrated audit does not satisfy the expected validation criteria.

### Custom output directory

Researchers may specify an alternative output directory:

```bash
F20_ROOT="/absolute/path/to/F20_data" \
F20_OUTPUT="/absolute/path/to/new_results" \
F20_MODE=completo \
python 25_master_reproduccion.py
```

The specified output directory must be new or empty and must remain separate from the Python source code directory.

## 8. Analytical workflow

The numbered scripts are executed in the following sequence:

| Script | Analytical procedure |
|---|---|
| 00 | Computational environment verification |
| 01 | Inspection of original data sources |
| 02 | Extraction of secondary schizophrenia diagnoses |
| 03 | Extraction of hospital discharges with schizophrenia |
| 04 | Integration of hospital discharge and diagnostic records |
| 05 | Identification of unique discharge-diagnosis combinations |
| 06 | Diagnostic code inventory |
| 07 | Linkage with the DGIS diagnostic catalogue |
| 08 | Application of the physical multimorbidity dictionary |
| 09 | Application of the adapted ADMISSION classification |
| 10 | Sensitivity analyses of the ADMISSION classification |
| 11 | Eligibility criteria and analytical population |
| 12 | Temporal and administrative data quality assessment |
| 13 | Physical multimorbidity network construction |
| 14 | Network topology |
| 15 | Network centrality and Leiden community detection |
| 16 | In-hospital mortality models |
| 17 | Community-derived multimorbidity patterns |
| 18 | Mortality models according to multimorbidity patterns |
| 19 | Mortality sensitivity analyses |
| 20 | Network comparisons and community stability |
| 21 | Descriptive epidemiology and temporal trends |
| 22 | Manuscript tables |
| 23 | Scientific figures |
| 24 | Integrated computational audit |

The workflow applies the clinical definitions established during the original research and recalculates the corresponding epidemiological and statistical results.

Archived Stata and R files are used as computational inputs and reference datasets where required by the individual scripts.

## 9. Expected analytical results

The following principal results were obtained during the original analyses and reproduced in the locally executed Python workflow.

### 9.1. Study population

| Indicator | Expected result |
|---|---:|
| Hospital discharges with schizophrenia identified | 94,072 |
| Unique discharge-diagnosis combinations | 159,221 |
| Eligible hospital discharges | 91,794 |
| In-hospital deaths | 1,145 |
| Hospitals represented | 1,013 |
| Discharges without physical conditions | 83,681 |
| Discharges with one physical condition | 6,023 |
| Discharges with physical multimorbidity | 2,090 |

### 9.2. Physical multimorbidity network

| Indicator | Expected result |
|---|---:|
| Physical conditions included in the dictionary | 34 |
| Physical conditions observed | 32 |
| Evaluated disease pairs | 496 |
| Active nodes in the principal network | 22 |
| Edges in the principal network | 55 |
| Isolated nodes | 10 |
| Network components | 11 |
| Overall network density | 0.110887 |
| Global transitivity | 0.433486 |

### 9.3. In-hospital mortality

The principal adjusted mortality model (M3) produced the following results:

| Indicator | Expected result |
|---|---:|
| Analytical sample | 91,788 |
| In-hospital deaths | 1,145 |
| Hospitals | 1,013 |
| Adjusted odds ratio | 0.854816 |
| Lower 95% confidence limit | 0.689227 |
| Upper 95% confidence limit | 1.060190 |
| p-value | 0.153312 |

The workflow also generates the complete mortality model sequence, diagnostic position interaction analyses, standardized probabilities, multimorbidity pattern analyses, and sensitivity analyses.

## 10. Computational validation

The final analytical script performs an integrated computational audit of the generated results.

The complete local Python execution performed on December 29, 2026, produced the following validation results:

| Validation indicator | Result |
|---|---:|
| Numbered scripts executed | 25 |
| Integrated audit checks | 136 |
| Successful checks | 136 |
| Failed checks | 0 |
| Pending checks | 0 |

The principal validation files generated by the workflow are:

```text
F20_auditoria_integral_python.csv
F20_manifiesto_reproducibilidad.csv
F20_software_python.csv
```

The master script requires all 136 integrated audit checks to be present and successful before reporting completion of the workflow.

Researchers should inspect the final audit report and compare the generated analytical outputs with the archived reference results.

### Auditing existing results

The integrated audit may be repeated without recalculating the preceding statistical analyses.

```bash
F20_ROOT="/absolute/path/to/F20_data" \
F20_OUTPUT="/absolute/path/to/existing_results" \
F20_MODE=auditoria \
python 25_master_reproduccion.py
```

This execution mode runs script 24 only.

### Verifying the analytical scripts without execution

The presence and syntax of the portable analytical scripts may be verified using:

```bash
F20_ROOT="/absolute/path/to/F20_data" \
F20_MODE=preparar \
python 25_master_reproduccion.py
```

This mode does not perform statistical analyses or establish the availability of all external data dependencies.

## 11. Reproducibility of stochastic network analyses

The Leiden community detection procedure includes stochastic optimization. Consequently, repeated executions and implementations in different computational environments may produce minor differences in community coassignment probabilities.

The selected community partitions obtained in Python and R were concordant at the three evaluated network thresholds, with an adjusted Rand index of 1.0.

The comparison of repeated community coassignment probabilities produced the following results:

| Indicator | Result |
|---|---:|
| Evaluated disease pairs | 231 |
| Numerical agreement within tolerance | 71.43% |
| Mean absolute difference | 0.005714 |
| Maximum absolute difference | 0.02 |
| Spearman correlation | 1.0 |
| Agreement in pairwise stability classifications | 100% |

These differences reflect the stochastic nature of repeated community detection rather than disagreement in the selected network partitions.

The original R network coordinates are supplied as reference inputs for graphical reproduction. Exact pixel-level identity of figures across operating systems and graphical environments is not assumed.

## 12. Scope of computational reproducibility

The Python implementation reproduces the analytical workflow conditional on the original administrative databases, the frozen clinical mappings, and the archived supplementary research files.

The study-specific physical multimorbidity dictionary and the Mexican adaptation of the ADMISSION classification represent clinical and methodological decisions established during the original research. The Python workflow applies these definitions rather than independently reconstructing the underlying clinical judgments.

Some archived Stata and R files constitute computational inputs, whereas others are used exclusively as numerical validation references. Accordingly, concordance with imported inputs should not be interpreted as independent verification of those inputs.

Successful computational reproduction does not constitute independent validation of the accuracy of the administrative records, clinical definitions, epidemiological assumptions, or causal interpretations.

The complete workflow has been executed and validated locally by the study team. Independent reproduction by an external investigator remains to be established.

## 13. Data access and responsible use

The original SAEH databases are available through the INSP data repository and are not redistributed here.

Third-party materials remain subject to the access and use conditions established by their respective providers.

Access to supplementary files containing individual hospital discharge records must comply with applicable data governance and redistribution requirements.

Researchers should maintain the original databases and generated discharge-level outputs in an appropriate local research environment.

## 14. Citation and correspondence

Researchers using this repository should cite the associated scientific manuscript, the original SAEH data source, and the relevant diagnostic classification materials.

Questions concerning the analytical procedures, computational implementation, supplementary research materials, or reproduction of the reported results may be directed to the study authors.

This repository was developed to facilitate computational reproducibility, methodological transparency, and independent verification of the reported scientific findings.
