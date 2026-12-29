# External data and validation requirements

The following list was compiled by inspecting the actual 25 portable scripts. Paths are relative to the directory specified by `F20_ROOT`. None of these files is included in the code-only package.

**Required:** needed for successful completion of the full master, including its final audit. **Recommended for full reference equivalence:** the code can proceed without the file, but part of the original validation is omitted. Supply all 25 listed inputs to reproduce every comparison performed in the verified local run.

| No. | Relative path | Script(s) | Role and access consideration | Status |
|---:|---|---|---|---|
| 1 | `base_egresos2008_2024.csv` | 00, 01, 03, 24 | National discharge microdata; obtain authorized exact snapshot from SAEH/INSP | Required |
| 2 | `Base_Saeh_afecciones_2008_2024/afecciones_2008_2024.csv` | 00, 01, 02, 04, 24 | National secondary-diagnosis microdata; obtain authorized exact snapshot from SAEH/INSP | Required |
| 3 | `construcción del diccionario/DIAGNOSTICOS_20240416.xlsx` | 07, 24 | DGIS diagnostic catalogue (April 2024 edition); obtain from the source, verify terms | Required |
| 4 | `construcción del diccionario/F20_diccionario_mm_v2.dta` | 08, 24 | Study-specific code-level clinical map (34 conditions); share only after review and authorization | Required |
| 5 | `construcción del diccionario/F20_multimorbilidad_auditada_v1.dta` | 08 | Stata reference for the individual discharge-level multimorbidity indicators; authorized access only | Recommended for full reference equivalence |
| 6 | `Cooper_ADMISSION_2024/Cooper_2024.xlsx` | 09, 24 | Original ADMISSION supplementary workbook; obtain from its original source, subject to its terms | Required |
| 7 | `Cooper_ADMISSION_2024/Cooper_original.dta` | 09 | Stata import of the supplementary workbook, for source comparison; review third-party terms | Required |
| 8 | `Cooper_ADMISSION_2024/Cooper_adaptado_v3.dta` | 09, 24 | Frozen Mexican adaptation and eligibility decisions; review source terms and team authorization | Required |
| 9 | `Cooper_ADMISSION_2024/Cooper_mapeo_v3.dta` | 09 | Code-to-condition mapping reference; review third-party terms and team authorization | Required |
| 10 | `Cooper_ADMISSION_2024/Cooper_egresos_v3.dta` | 09 | Discharge-level ADMISSION reference; authorized access only | Required |
| 11 | `Cooper_ADMISSION_2024/Cooper_sensibilidad_v1.dta` | 10 | Discharge-level sensitivity classification reference; authorized access only | Required |
| 12 | `elegibilidad y auditoría de la población analítica/F20_auditoria_covariables_v1.dta` | 11, 12, 22 | Discharge-level eligibility, temporal and administrative covariate references; authorized access only | Required |
| 13 | `sensibilidad de redes en R/F20_network_topology_sensitivity.csv` | 13, 14 | Aggregate R network topology reference; review before release | Required |
| 14 | `sensibilidad de redes en R/F20_network_centrality_sensitivity.csv` | 14, 15 | Disease-level R centrality reference; review before release | Required |
| 15 | `sensibilidad de redes en R/F20_network_communities_sensitivity.csv` | 15 | Disease-level R community membership reference; review before release | Required |
| 16 | `sensibilidad de redes en R/F20_leiden_threshold_sensitivity.csv` | 15 | Aggregate R Leiden results; review before release | Required |
| 17 | `sensibilidad de redes en R/F20_network_comparison_sensitivity.csv` | 20 | Aggregate R comparison between thresholds; review before release | Required |
| 18 | `epidemiología descriptiva y análisis de redes/F20_red_fisica_v1.dta` | 16, 18, 21 | Discharge-level Stata validation of the analytic population, samples and hospital grouping; authorized access only | Required |
| 19 | `patrones de multimorbilidad y mortalidad/F20_patrones_leiden.dta` | 17 | Discharge-level R/Stata principal pattern reference; authorized access only | Required |
| 20 | `patrones de multimorbilidad y mortalidad/F20_patrones_leiden_alt.dta` | 17 | Discharge-level alternative pattern reference; authorized access only | Required |
| 21 | `Figures/Figure_S1_Coassignment_matrix.csv` | 20, 24 | R disease-pair coassignment matrix; review before release | Required |
| 22 | `Figures/Figure_3_Network_coordinates.csv` | 23, 24 | Disease-level positions and labels from R; needed for the final coassignment audit even though the graph script can calculate a fallback layout | Required |
| 23 | `Figures/Figure_4_Panel_A_data.csv` | 23 | Aggregate comparison of original mortality model estimates; review before release | Recommended for full reference equivalence |
| 24 | `Figures/Figure_4_Panel_B_data.csv` | 23 | Aggregate comparison of original standardized contrasts; review before release | Recommended for full reference equivalence |
| 25 | `Figures/Figure_4_Panel_C_data.csv` | 23 | Aggregate comparison of original standardized probabilities; review before release | Recommended for full reference equivalence |

**Counts:** 21 required inputs for the unmodified master's successful completion, plus four recommended files to reproduce every original cross-validation comparison. File 5 is read conditionally by script 08; if absent, that script reports its comparison as pending, but the final master audit does not independently enforce this specific check. Files 23-25 are read conditionally by script 23 and are needed to verify the numerical equivalence of Figure 4.

The `F20_network_comparison_sensitivity.csv` and `Figure_S1_Coassignment_matrix.csv` are located recursively by script 20; exactly one file of each exact name may exist under `F20_ROOT`. Script 24 directly expects the latter file in `Figures/`. Maintain exact spelling and preserve the archived versions rather than substituting unrelated similarly named files.

The original `.ster`, `.smcl` and `.RData` files are valuable provenance and archival evidence, but the supplied Python pipeline does not directly load them. Some original Stata aggregate estimates are embedded as comparison benchmarks in the Python scripts. The numerical models are re-estimated from the reconstructed Python cohort. The code does not reconstruct the original clinical judgments from the ADMISSION workbook or DGIS catalogue alone.

## Data access and versioning

- SAEH source catalogue supplied by the study team: https://riisp.insp.mx/nada/catalog/19.
- Obtain the 2008-2024 source snapshot and its accompanying documentation. The original source CSVs were not included in the public code package.
- The frozen clinical mappings and the archived Stata/R validation inputs must be preserved, versioned and provided through an agreed authorized mechanism. No access mechanism or redistribution license for those materials is established by the code release itself.
- The seven individual-discharge reference files (5, 10, 11, 12, 18, 19 and 20) must not be made public merely because the underlying source catalogue is publicly accessible. Review all other inputs as well, including code-level frequency information and third-party rights.
- Script 24 hashes selected smaller sources and scripts; it records but does not hash the national CSVs. Compute and archive raw-source hashes separately when feasible if exact snapshot identity is needed by independent users.
