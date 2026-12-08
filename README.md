# README — OSF_FOLR_TAM_pan_cancer
> Preregistered quantitative systematic review of **FOLR2⁺ tumour-associated macrophages (TAMs) in pan-cancer**: direction of effect, effect modification, and a three-branch conclusion rule.
---
## Overview
This repository contains the frozen analysis pipeline for a systematic review and meta-analysis of the prognostic and clinicopathological significance of FOLR2⁺ TAMs across solid tumours, with colorectal cancer as a prespecified subgroup.
The pipeline is built around a shared data-preparation layer (`01R_scripts/00_setup.R`) that selects **one record per study** into `d_primary`. All downstream analysis scripts consume that same object, so the primary analysis, sensitivity analyses and three-branch decision refer to an identical study set. No individual patient data are stored here.
---
## Repository structure
```
├── 00Codebook/      # Screening, data-extraction and statistical-analysis codebooks (.pdf)
├── 01R_scripts/     # 11 frozen analysis scripts (.R); output/ is created at runtime
├── 02R_Markdown/    # Reproducible narrative documents (.Rmd)
├── 03logs/          # Run logs and session snapshots (.txt)
├── 04data/          # Analysis-ready, de-identified datasets (.csv)
├── 05outputs/       # Curated result tables, figures and objects for archiving
└── README.md
```
Each subfolder has its own `Readme.txt` describing what belongs there. `00Codebook/Readme.txt` is currently empty and will be completed before the first release.
---
## Requirements
- **R** ≥ 4.2 (validated on 4.4.3)
- **meta** ≥ 7.0-0 (validated on 8.5-0) — all primary pooling functions
- **boot** — paired bootstrap confidence intervals for reliability statistics
- **metafor** — used only by the exploratory trim-and-fill fallback in `publication_bias_funnel_egger.R`
```r
install.packages(c("meta", "boot", "metafor"))
```
---
## How to run
From the repository root, in a single R session:
```r
source("01R_scripts/00_setup.R")                     # source first, in the same session
source("01R_scripts/L1__meta_analysis_adjusted_HR.R") # note the double underscore
source("01R_scripts/L2_L3_pooled_effects.R")
source("01R_scripts/L4_direction_sign_test.R")
source("01R_scripts/Effect_modification.R")
source("01R_scripts/publication_bias_funnel_egger.R")
source("01R_scripts/sensitivity_analyses.R")
source("01R_scripts/three_branch_decision.R")
```
The input matrix is resolved in this order: environment variable `FOLR2_DATA_CSV` → `01R_scripts/extraction_matrix.csv` → `extraction_matrix.csv` in the repository root.
Reliability scripts are run separately and require two paired objects prepared by the caller:
```r
# ex : extraction data frame with paired columns, e.g. logHR_r1 / logHR_r2,
#      sample_size_r1 / sample_size_r2, detection_layer_r1 / _r2, ...
# scr: screening decisions with paired columns r1 / r2
source("01R_scripts/Kappa_Extraction_reliability.R")
source("01R_scripts/ICC21.R")
source("01R_scripts/Inter_rater_agreement.R")
```
The main analysis scripts stop with a clear message if `d_primary` is absent (i.e. `00_setup.R` was not sourced). The reliability scripts do not source `00_setup.R`.
---
## Analysis components
| Layer | Script                            | Purpose                                                                                                       |
| ----- | --------------------------------- | ------------------------------------------------------------------------------------------------------------- |
| L1    | `L1_meta_analysis_adjusted_HR.R`  | Primary random-effects meta-analysis of logHR, one effect per study, Hartung–Knapp CI and prediction interval |
| L2    | `L2_L3_pooled_effects.R`          | Dichotomous outcomes: pooled logOR / logRR with per-study continuity correction                               |
| L3    | `L2_L3_pooled_effects.R`          | Continuous outcomes: pooled Hedges' g                                                                         |
| L4    | `L4_direction_sign_test.R`        | Direction coding with **exact binomial sign test** and Wilson / Clopper–Pearson 95% CIs (not vote counting)   |
| —     | `Effect_modification.R`           | Univariable meta-regression and prespecified subgroup analyses                                                |
| —     | `publication_bias_funnel_egger.R` | Contour-enhanced funnel plot, Egger regression, exploratory trim-and-fill                                     |
| —     | `sensitivity_analyses.R`          | Eight prespecified sensitivity / robustness checks                                                            |
| —     | `three_branch_decision.R`         | Pro-tumour / anti-tumour / context-dependent classification per SAP                                           |
| —     | `Kappa_Extraction_reliability.R`  | Cohen's κ for categorical extraction fields                                                                   |
| —     | `ICC21.R`                         | ICC(2,1) for continuous extracted fields (`logHR`, raw `sample_size`)                                         |
| —     | `Inter_rater_agreement.R`         | Screening-agreement κ with paired record-level percentile and exploratory BCa CIs                             |
---
## Statistical conventions
- **Effect scale.** HR/OR are analysed on the natural-log scale; SE is reconstructed as `(log(upper) − log(lower)) / (2 × 1.96)`.
- **Random-effects estimator.** Restricted maximum likelihood (REML) for τ².
- **Inference.** Hartung–Knapp adjusted confidence intervals; prediction intervals use the HK method. No ad hoc HK variance correction is applied.
- **Study-level independence.** `d_primary` holds exactly one record per study, selected by prespecified priority (multivariable-adjusted > unadjusted; OS > DSS > PFS/DFS; longest follow-up). A strict adjusted-only analysis is retained as a sensitivity check.
- **Continuity correction.** Applied per study only to 2×2 tables with a zero cell; corrected totals are used in both the point estimate and its SE.
- **Certainty.** The most conservative GRADE rating across primary records is carried forward.
- **Sensitivity convention.** Checks that alter the CI method change only `method.random.ci`; the prediction-interval method stays at HK.
---
## Outputs
Main-analysis scripts write to `01R_scripts/output/`, which is created automatically. Curated copies for archiving belong in `05outputs/`. Files are never hand-edited; deleting `01R_scripts/output/` and re-running must regenerate every tabulated and graphical output.
```
L1_primary_summary.csv            L1_leave_one_out.csv
L1_sensitivity_adjusted_only.csv  L2_study_effects.csv
L2_OR_summary.csv                 L2_RR_summary.csv
L2_OR_leave1out.csv               L2_RR_leave1out.csv
L2_OR_forest.pdf                  L2_RR_forest.pdf
L3_study_effects.csv              L3_SMD_summary.csv
L3_SMD_leave1out.csv              L3_SMD_forest.pdf
L4_direction_sign_test.csv
effect_modification_metareg.csv   effect_modification_CRC_subgroup.csv
funnel_contour.pdf                egger_test.csv / egger_test.txt
trim_fill_summary.csv             trim_fill_exploratory.txt
sensitivity_leave_one_out.csv     sensitivity_summary.csv
three_branch_decision.csv
session_info.txt
```
The three reliability scripts currently print their estimates and interval comparisons to the console rather than writing CSV files; capture those logs into `03logs/` if a permanent record is needed.
---
## Runtime notes
Validated on R 4.4.3 / meta 8.5-0:
- `predict()` has no applicable method for objects of class `c("metagen", "meta")`; prediction bounds are read from `summarize_fit(m1)$pi_low / pi_high`.
- `metainf()` objects cannot be coerced with `as.data.frame()`; leave-one-out exports are constructed from documented list elements.
- `method.predict = "classic"` is not valid; only `method.random.ci` accepts `"classic"`. Passing it to `method.predict` silently falls back to the default.
---
## Reproducibility
- All randomness is seeded with `set.seed(20261208)`; bootstrap `B = 10000`.
- `sessionInfo()` is written to `01R_scripts/output/session_info.txt` on every run of `00_setup.R`.
- Tabular outputs are numerically identical on re-run with the same input and package versions; PDF files may differ in embedded creation timestamps.
---
## Data availability and licence
The repository is public. Zenodo is linked through the official GitHub integration: the first semantic-versioned release/tag (e.g. `v1.0.0`) is archived automatically and receives a version DOI, while a concept DOI resolves to the latest version. The manuscript cites the version DOI matching the analysis used; until a release exists, the GitHub repository is cited instead. Any OSF registration embargo applies to the registration record only and does not restrict these analysis assets.
Analysis scripts and de-identified data are released under **CC BY 4.0**; the protocol and codebooks under **CC0 1.0**. A `LICENSE` file should be added before the first Zenodo release.
---
## Contact 
Corresponding author: Fu Zexian fuzexian@hebeu.edu.cn
Zenodo DOI: https://doi.org/10.5281/zenodo.24988275
