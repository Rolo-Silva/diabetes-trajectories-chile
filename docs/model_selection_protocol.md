# Analysis protocol, chapter 1 (fixed 2026-12-10, before any refit)

Decisions confirmed by the author on 2026-12-10. Do not change them after
seeing results; any later change is reported as a deviation.

## 1. Primary analysis: binomial multilevel model (`R/09_glmm.R`)

- Counts, not proportions: `cbind(numerator, denominator - numerator)`,
  beta-binomial (overdispersion). Every comuna (no quintile exclusion).
- Time: natural spline of year (3 df) + 2020 indicator. Glycaemic control
  also has the definition indicators (all ages before 2014; 2017 onwards).
- Equity: IDC (z), urbanicity, zone, and their interactions with year.
- Levels: Servicio de Salud random intercept; comuna random intercept and
  slope (comuna nested in Servicio).
- Concordance (objective ii): bivariate model with correlated comuna
  intercepts and slopes of DRSC and EGCC (`glmm_re_correlations`).
- Outcomes:
  - DRSC primary: missing fundus rows are missing (`drsc_reporting`), with
    the reporting share kept as a flag.
  - EGCC primary: ages 15-79 from 2014, all ages 2011-2013 (flagged).
- Headline: distance to 80% coverage (`coverage_gap_80`), not the 50%
  threshold.

## 2. Sensitivity analyses, all fitted in the same run (`glmm_spec_grid()`)

| Spec | Change |
|---|---|
| `q1_exclusion` | published quintile-exclusion sample |
| `drsc_missing_as_zero` | missing fundus rows counted as zero (published) |
| `drsc_full_reporting` | only comuna-years where every establishment reports a fundus row |
| `dgcc_2017_2023` | EGCC 2017-2023 only |
| `dgcc_all_ages` | published all-ages EGCC definition |
| `no_june_cut` | drop comuna-years taken from the June cut (Coquimbo 2017) |
| `exclude_2020_2021` | drop the pandemic years |
| `no_servicio_level` | comuna level only |
| `binomial_olre` | binomial with observation-level random effect instead of beta-binomial |

Also: bivariate model on the quintile sample; Gaussian interaction model
weighted by registrants and with a Servicio level; multinomial
(pseudo-class) and ML three-step with CR1 standard errors by Servicio;
replication of the previous result with the comuna-code join.

## 3. Trajectory classes (LCMM): descriptive only

- Appendix A grid (structures A-I x 1-7 classes x 2 outcomes) in five
  variants, all run by default: `main` (published), `covid`, `reporting`,
  `all_comunas`, `beta_link`.
- Selection within each variant x outcome (`select_lcmm_models()`):
  converged; smallest class >= 5% of comunas; lowest BIC. Entropy is
  reported, not used. 3 and 4 classes are always reported side by side.
- The 2020 term is part of the primary LCMM specification (`covid`); `main`
  is kept as the published comparison.
- Report plainly if a one-class model with random effects has a lower BIC
  than the chosen class model.
- No group-based (binomial) trajectory model.

## 4. Wording fixed in advance

- "Stable": fitted change 2011-2023 under 5 percentage points.
- "No gradient": only if the 95% CI excludes differences larger than a
  pre-set margin; otherwise "no evidence of a gradient".
- "Programme glycaemic-control coverage", not "effective coverage".
- No causal or policy claims beyond the design.

## 5. Keys

The subject id of every model is the comuna code. `lcmm_class_keys` stops
the pipeline if a fitted model has an id that is not a comuna code of its
data. Summaries and class joins use `id`, never the name or row position.
