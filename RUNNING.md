# Running the coverage rebuild and the LCMM grid

The pipeline builds municipal coverage from the verified DEIS REM copy and fits the 126 candidate models of Appendix A (structures A to I, 1 to 7 classes, both outcomes), plus the pre-specified sensitivity variants (441 models in all). Fix the rules in `docs/model_selection_protocol.md` before the full run. It has no machine-specific paths: everything is set with environment variables.

## 1. Inputs

| Input | Where | Notes |
|---|---|---|
| `SERIES REM` folder | any path, set `REM_DIR` | needs `manifest.csv` and `P/<year>/SerieP_<year>.*` for 2011 to 2023 (about 0.9 GB). Every file is checked against the MD5 in `manifest.csv`; the run stops if one differs. |
| `DPA2018.xls` | repository root | already in the repository |
| `indice_desarrollo_comunal_pdf_excel.xlsx`, `comunas_pndr.xlsx` | any path, set `COVARIATE_DIR` | only needed for the targets after the grid (enrichment, multinomial, figures) |

Only the P series is needed: copy `SERIES REM/manifest.csv` and `SERIES REM/P/2011` to `SERIES REM/P/2023`, keeping the folder layout.

## 2. Packages

R 4.2 or later, with:

```r
install.packages(c("targets", "tarchetypes", "crew", "lcmm", "dplyr", "tidyr", "readxl", "janitor",
                   "readr", "stringr", "stringi", "lubridate", "forcats", "ggplot2", "glue", "purrr",
                   "patchwork", "cowplot", "ggsci", "scales", "psych", "MASS", "tibble", "rlang",
                   "nnet", "broom", "lme4", "lmerTest", "flexmix", "testthat", "sandwich"))
remotes::install_github("hlennon/LCTMtools")
```

`crew` is only needed to fit models in parallel.

## 3. Settings

| Variable | Default | Meaning |
|---|---|---|
| `REM_DIR` | none (required) | the `SERIES REM` folder |
| `COVARIATE_DIR` | none | folder with the two covariate files |
| `LCMM_WORKERS` | 1 | models fitted at once (needs `crew`); one model uses one core |
| `LCMM_REP` | 20 | random departures per gridsearch, as in Appendix A |
| `LCMM_MAXITER` | 1000 | iterations per departure, as in Appendix A |
| `LCMM_SMOKE` | false | `true` fits only structure A with 1 and 2 classes |
| `LCMM_VARIANTS` | main | comma-separated: `main`, `covid` (2020 term), `reporting` (missing fundus rows as missing; screening only), `all_comunas` (no quintile exclusion). All four: 441 models |

Seeds are fixed: the pipeline seed is 20261209 and each model has its own seed in `model_grid` (for example 101102 for structure A, screening, 2 classes), so any single model can be refitted and reproduced alone.

## 4. Run

From the repository root:

```sh
export REM_DIR="/path/to/SERIES REM"

# a. data only (seconds): coverage_data and the audit trail
Rscript -e 'targets::tar_make(names = c(coverage_data, coverage_data_all_years, june_substitutions))'

# b. smoke test of the model machinery (minutes)
LCMM_SMOKE=true Rscript -e 'targets::tar_make(names = lcmm_fit_log)'
Rscript -e 'print(targets::tar_read(lcmm_fit_log))'

# c. the full grid with all variants (441 models; days on one core, hours with many workers)
Rscript -e 'targets::tar_invalidate(c(model_grid, lcmm_fit))'   # only after a smoke test
LCMM_VARIANTS=main,covid,reporting,all_comunas LCMM_WORKERS=30 nohup Rscript -e 'targets::tar_make(names = c(lcmm_fit_log, lcmm_class_keys, lcmm_class_count_comparison, lcmm_selected, all_named_models, all_variant_models, model_adequacy_table, binomial_fit_summary))' > grid.log 2>&1 &
```

The grid can be stopped and restarted: finished models are kept in `_targets/` and are not refitted. Check progress with `targets::tar_progress_branches()` and each model's status, BIC and time in `tar_read(lcmm_fit_log)`.

## 5. What to bring back

`_targets/objects/all_named_models`, `all_variant_models`, `lcmm_fit_log`, `lcmm_class_keys`, `lcmm_class_count_comparison`, `lcmm_selected`, `binomial_fits`, `binomial_fit_summary`, `model_adequacy_table`, `coverage_data` and `june_substitutions`. The data are public aggregates.

## 6. Before running the targets after the grid

Figures, enrichment and cross-classification read `4class_cubic_nre_*` models and fixed class labels (for example "Increasing", "Lowest"). After the refit the selected models and the order of the classes can change, so choose the models and relabel the classes before running `tar_make()` for everything.

## What changed in the data (December 2026 audit)

- Yearly files come from the verified `SERIES REM` copy. The 2016, 2019 and 2021 files used before were older DEIS releases.
- Coquimbo 2017 uses the June cut, because the December file holds 11 of its 139 establishments. `datosf_2017.xlsx` is no longer used.
- Glycaemic control (`dgcc`) is restricted to ages 15 to 79 from 2014: from 2017 the HbA1c below 7% row excludes people aged 80 or over, while the denominator includes them. 2011 to 2013 have no 80+ band and keep all ages (`egcc_all_ages_flag`). The published all-ages definition is kept as `dgcc_all_ages`.
- `drsc_reporting` gives screening coverage among establishments that report a fundus row, for sensitivity.
- The model subject `id` is the comuna code (`as.integer(id_comuna)`, e.g. 5101), not a sort position, so classes always map back to the right municipality. Summaries and the class join use `id`, not the comuna name.
- Numerators and denominators (`*_num`, `*_den`) are kept for the binomial models, and `covid2020` marks 2020.
- Decimal cells are rounded instead of becoming missing (Cerro Navia 2012 is back). Exact duplicate rows are dropped; for one conflicting duplicate (2021, establishment 101702, fundus row) the larger value is kept.
- The exclusion rules are unchanged (pooled lowest quintile, at least two years, DRSC truncated at 1). `coverage_data_all_years` has no quintile exclusion.
