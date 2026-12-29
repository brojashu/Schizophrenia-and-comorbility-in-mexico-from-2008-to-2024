# Physical multimorbidity and in-hospital mortality in hospitalizations with schizophrenia in Mexico, 2008-2024

Python reproduction package for the analysis of records from the Mexican Automated Hospital Discharge Subsystem (SAEH). The unit of analysis is the hospital discharge, not the individual patient.

## Reproduction status

On 2026-12-29, the portable master was executed locally from the original administrative CSVs, the frozen clinical mappings and the Stata/R validation references. All 25 numbered scripts (00-24) ran automatically into a new results directory. The final audit reported **136/136 successful checks, zero errors and zero pending checks**. See [VALIDATION.md](VALIDATION.md) for the scope and limitations of this verification.

The original statistical implementation used Stata/SE 19.0 and R 4.5.1. The Python scripts recalculate the analysis and compare the relevant outputs with archived reference data and numerical benchmarks. This package does not invoke Stata or R.

## Repository contents

- `25_master_reproduccion.py`: orchestration of the entire Python workflow.
- `scripts/`: 25 numbered analysis and validation scripts, plus the shared path configuration `f20_config.py`.
- `requirements.txt`: pinned direct Python dependencies.
- `path_conversion_manifest.csv`: SHA-256 fingerprints of the original local and portable analysis scripts.
- [DATA_REQUIREMENTS.md](DATA_REQUIREMENTS.md): exact external file requirements, paths, roles and disclosure considerations.
- [VALIDATION.md](VALIDATION.md): aggregate evidence of the full local run and known limitations.

No individual hospital discharge records, derived microdata, clinical mapping files, reference datasets, full execution logs or figures are included in this code-only package.

## 1. Software

The locally validated environment was Python 3.14.8 on macOS 27.3 (arm64). Create an isolated environment and install the pinned direct dependencies:

    python3 -m venv .venv
    source .venv/bin/activate
    python -m pip install -r requirements.txt

The commands above use a macOS/Linux shell; on Windows use the equivalent virtual-environment activation command and adapt the environment-variable syntax. Other Python releases, operating systems and dependency builds have not been tested. The requirements file pins direct dependencies, not an exhaustive transitive lockfile.

## 2. External research files

Provide a local research-data directory outside the public code repository. Its layout must match [DATA_REQUIREMENTS.md](DATA_REQUIREMENTS.md).

The two administrative sources are available through the INSP SAEH data catalogue (https://riisp.insp.mx/nada/catalog/19). Obtain the study's exact 2008-2024 snapshot and preserve its structure and encoding. The national CSVs used locally were approximately 10.276 GiB (discharges) and 1.612 GiB (secondary diagnoses). Use the original DGIS diagnostic catalogue edition and the study's frozen 34-condition dictionary and adapted ADMISSION classification. The archived cross-validation files also must be made available through an authorized route.

The supplementary ADMISSION workbook, DGIS catalogue, and all record-level reference data are subject to their applicable terms. This code release is not a grant of permission to redistribute third-party materials or identifiable/de-identified hospital records. Please contact the study authors concerning access to the curated files and validation datasets, subject to the applicable access conditions.

**This is a reproducible Python implementation conditional on the specified inputs, not a standalone raw-CSV-only reconstruction of the clinical mapping decisions or a complete archive of the Stata/R reference implementation.** The code contains study-specific numerical benchmark values transcribed from the original analyses for validation.

## 3. Execute the complete workflow

From the repository root, in the activated environment:

    F20_ROOT="/absolute/path/to/project-data" F20_MODE=completo python 25_master_reproduccion.py

The master runs scripts 00-24 in numeric order, streams the source CSVs during extraction, and stops if a subprocess exits with an error. It creates a timestamped results directory below `F20_ROOT`, logs each run, and checks the final audit. An alternative output directory can be specified with `F20_OUTPUT`; for a full run it must be new or empty.

Allow sufficient storage for the source files, the derived tables and figures. The tested setup had approximately 44 GiB of free space at the start of the complete run. Do not use the repository itself as the output directory.

## 4. Audit existing results (no re-estimation)

    F20_ROOT="/absolute/path/to/project-data" F20_OUTPUT="/absolute/path/to/existing-results" F20_MODE=auditoria python 25_master_reproduccion.py

This runs only script 24 and refreshes the final audit reports. If `F20_OUTPUT` is omitted, the default audit target is `F20_ROOT/reproduccion_python`. The master backs up known prior audit reports; it does not rerun scripts 00-23.

## 5. Check the code without analysis

    F20_ROOT="/absolute/path/to/project-data" F20_MODE=preparar python 25_master_reproduccion.py

When executed within the portable package, this mode checks script presence and syntax. In the original local development setting, it also supported conversion of absolute local paths into configurable paths and creation of a separate code package. These checks do not establish that data dependencies are present or that analyses have run.

## 6. Execution order

| Scripts | Stage |
|---|---|
| 00-01 | Environment and source inspection |
| 02-05 | F20 cohort extraction, diagnostic integration and deduplication |
| 06-08 | Diagnostic inventory, DGIS linkage and application of the frozen physical multimorbidity dictionary |
| 09-10 | Adapted ADMISSION mapping and sensitivity definitions |
| 11-12 | Eligibility, covariates and temporal/institutional quality audit |
| 13-15 | Co-occurrence networks, topology, centrality and Leiden community detection |
| 16-19 | Mortality models, community-derived patterns, pattern mortality and sensitivity models |
| 20 | Network comparison and community coassignment stability |
| 21-22 | Descriptive analyses, trends and manuscript tables |
| 23 | Scientific figures |
| 24 | Integrated audit, software inventory and file manifest |

## 7. Validation and limitations

The full local run reproduced the benchmarks for the 91,794 eligible discharges, 1,145 in-hospital deaths, 2,090 discharges with at least two physical conditions, the main network with 22 active nodes and 55 edges, and the compared mortality models within the specified tolerances.

The selected Leiden partitions agreed with the R references (ARI = 1.0 at the three tested thresholds). The repeated stochastic realizations were not numerically identical: 71.43% of the 231 coassignment probabilities agreed within numerical tolerance, with maximum absolute difference 0.02 and Spearman correlation 1.0. All pair stability classifications agreed. This distinction matters when reproducing the supplementary stability heatmap.

The complete run was verified locally against the existing benchmark files. Independent execution by a third party, with an independently acquired exact source snapshot, remains unverified. Raw national CSV SHA-256 hashes were not calculated by script 24, which intentionally avoids an additional read of these large inputs. The original graphical coordinates were reused when available; the existence of the figure files does not establish pixel-level visual identity.

Do not interpret successful computational reproducibility as an independent validation of the clinical case definitions, causal assumptions or accuracy of the administrative data.

## 8. Repository hygiene

The supplied `.gitignore` excludes local datasets, reference files, generated results, runtime logs and prior audit backups. Only code, documentation and the script-conversion hash manifest should be version-controlled by default. Do not add restricted data using forced Git staging. Review the terms of the clinical/reference materials and the authorization of the research team before distributing any additional assets.
