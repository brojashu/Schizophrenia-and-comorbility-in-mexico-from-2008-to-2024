# Local computational verification

**Date:** 2026-12-29  
**Implementation:** Python 3.14.8, macOS 27.3, arm64; direct package versions are recorded in `requirements.txt`.  
**Evidence:** console output of the complete master execution supplied by the analyst. The two fragments show the same timestamped run and together cover scripts 00-24.

| Check | Observed |
|---|---:|
| Numbered scripts executed automatically in full mode | 25 |
| Final audit checks marked OK | 136 |
| Errors or pending checks | 0 |
| Original discharge records read | 44,844,719 |
| Original secondary-diagnosis records read | 46,598,490 |
| F20 secondary diagnosis records | 16,941 |
| Unique discharges with F20 coded as secondary | 16,815 |
| Initial F20 discharge cohort | 94,072 |
| Long-form diagnostic records | 166,920 |
| Unique discharge-code pairs | 159,221 |
| Observed distinct CIE-10 codes | 2,802 |
| DGIS code linkage coverage | 100% |
| Eligible discharges | 91,794 |
| Deaths during eligible hospitalizations | 1,145 |
| Eligible discharges with physical multimorbidity (at least two conditions) | 2,090 |
| Common mortality-model sample | 91,788 |
| Eligible hospitals/establishments | 1,013 |
| Main-network active nodes | 22 |
| Main-network edges | 55 |
| Scientific figures produced (including supplement) | 5 |
| Figure files (SVG, PDF and PNG) | 15 |
| Files inventoried in the final audit | 126 |

## Numerical comparison

The final checks of the primary mortality models, community-pattern mortality models and sensitivity mortality models reported no discordances for the evaluated model estimates, standard errors or likelihoods within the specified tolerances. There are respectively six, ten and sixteen model entries in these three validation files; these are not necessarily 32 distinct model specifications.

The optimal Leiden partitions at minimum co-occurrence thresholds 3, 5 and 10 agreed with the archived R partitions (adjusted Rand index 1.0 for each). All 20 network comparison metrics agreed. The 231 coassignment-pair classifications agreed (129 always separated, 36 always together, 66 unstable). Numerical coassignment probabilities agreed within the tolerance used for counting exact agreement in 71.43% of pairs; mean absolute difference was 0.0057143, maximum absolute difference 0.02, and Spearman correlation 1.0.

## Package review

After the full local run, the code-only ZIP was reviewed. The 25 portable numbered script files were verified against the SHA-256 fingerprints recorded in `path_conversion_manifest.csv`. All 27 Python files (the 25 numbered scripts, the master, and the shared configuration module) compiled successfully. A ZIP filename encoding issue affecting the accented filename of script 01 was corrected without changing the file contents. No analytical script or master code was modified during this packaging review.

There were no hospital-level or discharge-level data files, reference datasets or runtime logs in the submitted code ZIP. Source code was screened for recognizable personal local paths and obvious credential strings; this is not a formal privacy, security, licensing or research-ethics review.

## Boundaries of the verification

- The verified run used the original data/files and clinical mappings available to the study team; a third party has not yet independently reproduced it.
- The 136 automated audit checks are predefined benchmarks, not exhaustive checks of all possible errors. In particular, some comparisons in individual scripts are conditional, and the final audit also checks the presence of figures rather than their visual identity.
- The primary diagnostic map and adapted ADMISSION map embody prior frozen clinical decisions. Their scientific validity is not established solely by cross-language agreement.
- Repeated stochastic algorithmic realizations can differ across implementations or environments despite equivalent selected partitions.
- The original graphical layout can be reused from R; figures were regenerated, not verified for graphical identity.
- The code archive has been checked without the underlying research datasets; access to all documented inputs remains a precondition for an independent full run.
