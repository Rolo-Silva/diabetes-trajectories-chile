# Running the analysis: fit in the TRE, analyse on the Mac

Two machines, one pipeline:

- **Fitting machine** (NEL DESP TRE, many cores): only the LCMM fits (Appendix A grid in tiers, and the Appendix A stability refits). Each fit is written to its own file in `lcmm_export/`.
- **Analysis machine** (the Mac): reads `lcmm_export/` instead of refitting (`LCMM_IMPORT_DIR`) and runs everything else: GLMMs and their sensitivity analyses, adequacy tables, selection, stability comparison, replication, three-step, tables and figures.

Nothing here has a machine-specific path; everything is set with environment variables. Rules: `docs/model_selection_protocol.md`.

## 1. Inputs

| Input | Where | Notes |
|---|---|---|
| `SERIES REM` folder | any path, set `REM_DIR` | needs `manifest.csv` and `P/<year>/SerieP_<year>.*` for 2011 to 2023 (about 0.9 GB). Every file is checked against the MD5 in `manifest.csv`; the run stops if one differs. |
| `DPA2018.xls` | repository root | already in the repository |
| `indice_desarrollo_comunal_pdf_excel.xlsx`, `comunas_pndr.xlsx` | any path, set `COVARIATE_DIR` | only needed for the targets after the grid (enrichment, multinomial, figures) |

Only the P series is needed: copy `SERIES REM/manifest.csv` and `SERIES REM/P/2011` to `SERIES REM/P/2023`, keeping the folder layout.

## 2. Packages, including a TRE without internet

R 4.2 or later. Packages: `targets tarchetypes crew lcmm dplyr tidyr readxl janitor readr stringr stringi lubridate forcats ggplot2 glue purrr patchwork cowplot ggsci scales psych MASS tibble rlang nnet broom lme4 lmerTest glmmTMB testthat sandwich renv`, plus `LCTMtools` from GitHub (`hlennon/LCTMtools`). The fitting machine needs only `targets tarchetypes crew lcmm dplyr tidyr readxl purrr tibble rlang`.

If the TRE has no internet, build a package bundle on the Mac and carry it in with the code:

```r
# on the Mac, same R minor version as the TRE
pk <- c("targets", "tarchetypes", "crew", "lcmm", "dplyr", "tidyr", "readxl", "purrr", "tibble", "rlang")
deps <- tools::package_dependencies(pk, db = available.packages(), recursive = TRUE)
all <- unique(c(pk, unlist(deps)))
all <- setdiff(all, rownames(installed.packages(priority = "base")))
dir.create("tre_packages")
download.packages(all, destdir = "tre_packages", type = "source")
tools::write_PACKAGES("tre_packages", type = "source")
renv::snapshot(packages = pk, lockfile = "tre_packages/renv.lock")   # versions, for the record
```

```r
# in the TRE (needs a compiler for lcmm; ask the TRE team if not available)
install.packages(c("targets", "tarchetypes", "crew", "lcmm", "dplyr", "tidyr", "readxl", "purrr", "tibble", "rlang"),
                 repos = paste0("file://", normalizePath("tre_packages")), type = "source")
```

What goes into the TRE: this repository, the bundle, and `SERIES REM/manifest.csv` + `SERIES REM/P/2011` to `P/2023` (public aggregate DEIS data, about 0.9 GB). No person-level data is used. What comes out: `lcmm_export/` (fitted models on public aggregates) and `run.log`.

## 3. Settings

| Variable | Default | Meaning |
|---|---|---|
| `REM_DIR` | none (required) | the `SERIES REM` folder |
| `COVARIATE_DIR` | none | IDC and PNDR files (analysis machine only) |
| `LCMM_WORKERS` | 1 | fits run at once (needs `crew`); one fit uses one core |
| `LCMM_VARIANTS` | `1` | tiers and/or variant names: `1` = main (126); `2` = covid, reporting, all_comunas (315); `3` = beta_link (126). E.g. `1,2` |
| `LCMM_REP` | 20 | random departures per gridsearch (Appendix A) |
| `LCMM_MAXITER` | 1000 | iterations per departure (Appendix A) |
| `LCMM_SMOKE` | false | `true` fits 8 small models and times this machine |
| `RESAMPLING_SEEDS` | 20 | seeds per stability scenario |
| `LCMM_RESAMPLING_STRUCTURE` | `C` | structure refitted in the stability analyses |
| `LCMM_EXPORT_DIR` | `lcmm_export` | where each fit is written |
| `LCMM_IMPORT_DIR` | empty | analysis machine: read fits from here instead of fitting |

Seeds are fixed per model (`model_grid$seed`, `resampling_grid$seed`), so any model can be refitted alone. Finished fits are stored in `_targets/` and never refitted: an interrupted run resumes, and a later tier only fits its own models. Within a tier the slowest structures (G and I, many classes) start first.

## 4. Run time (previous run and estimate)

The previous run's final fits are in `data/previous_lcmm_runtimes.csv` (lcmm's `$runtime`, which excludes the 20 gridsearch departures). They took 1.3 hours in all, almost all of it in structures G and I (proportional variance): three models did not converge in 500 iterations and took 17 to 36 minutes for the final fit alone. Each departure can run up to 1,000 iterations, so the departures, not the final fits, set the time. The smoke test measures this machine and writes `lcmm_runtime_estimate`, with two scenarios: departures that stop at about 100 iterations, and departures that all run to 1,000. Values for 30 workers at the previous machine's speed:

| Block | Fits | CPU hours (100 / 1000 it.) | Wall hours, 30 workers |
|---|---|---|---|
| Tier 1, main | 126 | 67 / 660 | 4 / 36 |
| Tier 2, covid + reporting + all_comunas | 315 | 170 / 1,620 | 6 / 54 |
| Tier 3, beta_link (x3 assumed) | 126 | 200 / 1,970 | 11 / 108 |
| Stability refits (structure C) | 1,120 | upper bounds, see smoke test | |

These are rough: run times per iteration come from final fits, and for models that converged in one iteration they include fixed overheads. Use the smoke-test estimate, not this table, to plan.

## 5. Run

### a. Fitting machine (TRE)

```sh
export REM_DIR="/path/to/SERIES REM"

# 1. data (seconds) and smoke test with timing (minutes)
LCMM_SMOKE=true Rscript -e 'targets::tar_make(names = c(coverage_data, lcmm_fit_log, lcmm_runtime_estimate))'
Rscript -e 'print(targets::tar_read(lcmm_fit_log)); print(targets::tar_read(lcmm_runtime_estimate))'
Rscript -e 'targets::tar_invalidate(c(model_grid, lcmm_fit, lcmm_export))'

# 2. tier 1 and the stability refits
LCMM_WORKERS=30 LCMM_VARIANTS=1 nohup Rscript -e 'targets::tar_make(names = c(lcmm_export, lcmm_fit_log, resampling_export))' > run.log 2>&1 &

# 3. later, tiers 2 and 3 (tier 1 fits are kept)
LCMM_WORKERS=30 LCMM_VARIANTS=1,2 nohup Rscript -e 'targets::tar_make(names = c(lcmm_export, lcmm_fit_log))' >> run.log 2>&1 &
LCMM_WORKERS=30 LCMM_VARIANTS=1,2,3 nohup Rscript -e 'targets::tar_make(names = c(lcmm_export, lcmm_fit_log))' >> run.log 2>&1 &
```

Progress: `targets::tar_progress_branches()`; per-model status, BIC, entropy and minutes: `tar_read(lcmm_fit_log)`. Bring back the `lcmm_export/` folder (one `.rds` per fit, and `lcmm_export/resampling/`).

### b. Analysis machine (Mac)

```sh
export REM_DIR="/Users/.../SERIES REM" COVARIATE_DIR="/Users/.../covariates"
export LCMM_IMPORT_DIR="/path/to/lcmm_export" LCMM_VARIANTS=1,2,3   # the tiers that were fitted
LCMM_WORKERS=6 Rscript -e 'targets::tar_make()'
```

With `LCMM_IMPORT_DIR` set, `lcmm_fit` and `resampling_fit` read the exported files (and stop if a file or seed is missing), so nothing is refitted. The GLMMs (16 + 2 bivariate, about 0.5 to 2 minutes each) and their 280 stability refits (about 0.5 minutes each) run here. The GLMM targets do not depend on any LCMM target and can run first: `targets::tar_make(names = c(glmm_fit_summary, glmm_spec_comparison, glmm_re_correlations, coverage_gap_80, glmm_resampling_summary))`.

## 6. After the run

Figures, enrichment, cross-classification, multinomial and three-step targets read the `4class_cubic_nre_*` models and fixed class labels (for example "Increasing"). After the refit the class order can change: relabel and rerun those targets. They take seconds and refit nothing.

## 7. Effective coverage of type 2 diabetes (national and regional; Mac only)

Code: `R/13_effective_coverage.R`, targets in section 19 of `_targets.R`. Run on the Mac:
`targets::tar_make(names = c(effective_coverage_file, p4_region_totals_file, ens_effcov_files))`. Needs `SERIES REM/P/2011` to `P/2025` and packages `survey`, `haven`.

| Input | Local copy (December 2026) | Setting |
|---|---|---|
| ENS 2016-17 microdata (.sav) | `erec-chile/data-raw/prepared/ENS2016-2017.sav` (codebook and manual in `ARVO 2027 - Chile/Encuesta Nacional de Salud, Chile ENS2016-2017.zip`) | `ENS_2016_FILE` |
| INE estimates and projections base 2017, comuna x sex x five-year group, 2002-2035 | `ARVO 2027 - Chile/data/raw/ine/estimaciones-y-proyecciones-2002-2035-comuna-y-area-urbana-y-rural*.xlsx` | `INE_POPULATION_FILE` |
| INE estimates and projections base 2024, national, single age (optional) | `ARVO 2027 - Chile/data/raw/ine/estimaciones-y-proyecciones-de-poblacion-1992-2070_base-2024_base-de-datos.xlsx` | `INE_2024_FILE` |
| FONASA beneficiaries by region, sex and age group, by year (optional; not held) | FONASA open data | `FONASA_FILE`: csv with year, id_region ("01".."16"), sex (men/women), age_lower, age_upper, beneficiaries |
| ENS 2009-10 report tables (no microdata) | `data/ens_2010_report.csv`, transcribed from `data/sources/ens_2009_2010_report_part1.txt` (Tablas V.2.4.6 and V.2.4.10) | in the repository |

ENS weights: `Fexp_F1F2EX1p_Corr` (questionnaire F1 crossed with laboratory Ex1), design `Conglomerado`/`Estrato`, as the database manual prescribes. The official 12.3% (ages 15+) is close to the microdata estimate for glucose >= 126 or self-reported diagnosis: 12.5% (95% CI 11.1 to 13.8), excluding respondents with neither a glucose result nor a diagnosis; counting them as without diabetes gives 11.9%. The official figure is the survey's derived variable DMTayuno (same definition, glucose counted only after >= 8 h fasting) with weight Fexp_EX1p_Corr: 12.4%.

Outputs in `outputs/effective_coverage/`: `effective_coverage_region_year.csv` (need, in care, controlled, care coverage, effective coverage, control among those in care; region and Chile x year x scenario x definition x population source), `p4_region_totals.csv` (REM numerators, all ages), `ens_prevalence.csv`, `ens_cascade_2017.csv` (ENS cascade: aware, medicated, HbA1c measured, HbA1c < 7%; all and by FONASA/ISAPRE).

## What changed in the data (December 2026 audit)

- Yearly files come from the verified `SERIES REM` copy. The 2016, 2019 and 2021 files used before were older DEIS releases.
- Coquimbo 2017 uses the June cut, because the December file holds 11 of its 139 establishments. `datosf_2017.xlsx` is no longer used.
- Glycaemic control (`dgcc`) is restricted to ages 15 to 79 from 2014: from 2017 the HbA1c below 7% row excludes people aged 80 or over, while the denominator includes them. 2011 to 2013 have no 80+ band and keep all ages (`egcc_all_ages_flag`). The published all-ages definition is kept as `dgcc_all_ages`.
- `drsc_reporting` gives screening coverage among establishments that report a fundus row, for sensitivity.
- The model subject `id` is the comuna code (`as.integer(id_comuna)`, e.g. 5101), not a sort position, so classes always map back to the right municipality. Summaries and the class join use `id`, not the comuna name.
- Numerators and denominators (`*_num`, `*_den`) are kept for the binomial models; flags `covid2020`, `post2017`, `june_cut`, `reporting_share`, `full_reporting`.
- `data/previous_run_classes.csv`: coverage and 4-class assignments from the previous targets store, for `published_replication`.
- Decimal cells are rounded instead of becoming missing (Cerro Navia 2012 is back). Exact duplicate rows are dropped; for one conflicting duplicate (2021, establishment 101702, fundus row) the larger value is kept.
- The exclusion rules are unchanged (pooled lowest quintile, at least two years, DRSC truncated at 1). `coverage_data_all_years` has no quintile exclusion.
