# Scope and current status

Project: Physical multimorbidity networks and in-hospital mortality among hospitalizations with schizophrenia in Mexico, 2008–2024.

This repository currently contains only an organizational scaffold. No original Stata/R scripts have been migrated; no Python implementation has been executed; and no cross-language verification has been performed.

## Reproducibility strategy

1. Preserve and inventory scripts actually executed in Stata and R, with their provenance and execution order.
2. Reconstruct eligibility, diagnostic mappings, descriptive estimates, regression models, network analyses and sensitivity analyses in Python using independently obtained original SAEH data.
3. Define numerical tolerances and random-algorithm stability criteria before comparing results against the Stata/R reference implementation.
4. Investigate substantive differences instead of modifying analytic decisions merely to force agreement.
5. Publish reviewed code, metadata and aggregate results only after license, attribution and data-disclosure checks.

Third-party SAEH files and clinical mappings are not automatically licensed under this repository's MIT license. Raw records should not be committed.
