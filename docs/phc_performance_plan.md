# Primary care performance trajectories and their contribution to effective coverage (DRAFT)

Status: prototype on the verified REM extracts; design decisions pending Rolando.

## Question
How did primary care performance in type 2 diabetes evolve across comunas in 2014-2025, and how much of the change and of the between-comuna variation in effective coverage comes from reaching people with diabetes (care coverage) versus controlling them once in care (control)?

## Difference from chapter 1
Chapter 1 models trajectories of control among people in care (EGCC) and fundus screening coverage among people in care. Here the denominator is the estimated population with diabetes, so the new quantity is care coverage C and effective coverage E = C x Q. Q (= EGCC 15-79) enters only as a component.

## Definitions (ages 15-79, December cut, 2014-2025)
- need: ENS sex x age prevalence (2016-17 microdata; 2009-10 report tables), linear 2010-2017 then flat, x INE base 2017 comuna population. Indirect: no geographic variation beyond age-sex structure (ENS 2009-10 found no significant regional differences except lower Los Lagos).
- C = in care (P4150602) / need; Q = HbA1c < 7% (P4180300) / in care; E = C x Q.

## Analyses (R/14_phc_performance.R, _targets.R section 20)
1. Descriptive comuna distributions of C, Q, E per year.
2. Exact log decomposition of the change in E (dlog E = dlog C + dlog Q), national and per comuna, 2014-2025 and 2014-2019.
3. Joint growth model: stacked negative binomial GLMM (glmmTMB), in care with offset log need and controlled with offset log in care; outcome-specific natural spline of time, COVID term (2020-2021), correlated comuna random intercepts and slopes for both outcomes, Servicio intercepts. Between-comuna variance of the E slope = var(C slope) + var(Q slope) + 2 cov.
4. Sensitivity: prevalence scenarios (flat2017, flat2010, extrap, CI bounds), fpg_only, comunas with C > 1 excluded, Servicio level.
