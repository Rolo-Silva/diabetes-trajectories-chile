# Running the effective-coverage targets

Code: `R/12_rem_p4.R` (REM reader), `R/13_effective_coverage.R`, `R/14_phc_performance.R`, `R/15_effcov_outputs.R`; targets in sections 18 and 19 of `_targets.R`. Run on the Mac:
`targets::tar_make(names = c(ens_effcov_files, effective_coverage_file, national_ec_bootstrap_files, national_ec_series_file, phc_performance_files, effcov_paper_files))`; the paper tables and figures are written to `outputs/effcov_paper/`. Set `REM_DIR` to the `SERIES REM` folder. Needs `SERIES REM/P/2011` to `P/2025` and packages `survey`, `haven`, `glmmTMB`, `patchwork`.

| Input | Local copy (December 2026) | Setting |
|---|---|---|
| ENS 2016-17 microdata (.sav) | `erec-chile/data-raw/prepared/ENS2016-2017.sav` (codebook and manual in `ARVO 2027 - Chile/Encuesta Nacional de Salud, Chile ENS2016-2017.zip`) | `ENS_2016_FILE` |
| INE estimates and projections base 2017, comuna x sex x five-year group, 2002-2035 | `ARVO 2027 - Chile/data/raw/ine/estimaciones-y-proyecciones-2002-2035-comuna-y-area-urbana-y-rural*.xlsx` | `INE_POPULATION_FILE` |
| INE estimates and projections base 2024, national, single age (optional) | `ARVO 2027 - Chile/data/raw/ine/estimaciones-y-proyecciones-de-poblacion-1992-2070_base-2024_base-de-datos.xlsx` | `INE_2024_FILE` |
| FONASA beneficiaries by region, sex and age group, by year (optional; not held) | FONASA open data | `FONASA_FILE`: csv with year, id_region ("01".."16"), sex (men/women), age_lower, age_upper, beneficiaries |
| ENS 2009-10 microdata (.sav, SPSS release of July 2012; the MINSAL download is a RAR archive) | set by the user | `ENS_2010_FILE` |

ENS weights: `Fexp_F1F2EX1p_Corr` (questionnaire F1 crossed with laboratory Ex1), design `Conglomerado`/`Estrato`, as the database manual prescribes; for 2009-10, `FEXP_ex`, `conglomerado1`/`estrato`. The official 12.3% (ages 15+) is close to the microdata estimate for glucose >= 126 or self-reported diagnosis: 11.9% (12.7% counting diagnosis only in pregnancy).

Outputs in `outputs/effective_coverage/`: `effective_coverage_region_year.csv` (need, in care, controlled, care coverage, effective coverage, control among those in care; region and Chile x year x scenario x definition x population source), `p4_region_totals.csv` (REM numerators, all ages), `ens_prevalence.csv`, `ens_cascade_2017.csv` (ENS cascade: aware, medicated, HbA1c measured, HbA1c < 7%; all and by FONASA/ISAPRE).
