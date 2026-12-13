# Primary care performance trajectories and their contribution to effective coverage

Status: design approved by Rolando 2026-12-13 (all six decisions): comuna unit with indirect need, Servicio as robustness; joint GLMM of C and Q primary, LCMM only descriptive and only in the TRE; exact log decomposition plus slope-variance partition; 2014-2025; separate paper from chapter 1 centred on C and E (Q only as a component); comunas with C > 1 kept untruncated, excluded in a sensitivity analysis.

## Question
How did primary care performance in type 2 diabetes evolve across comunas in 2014-2025, and how much of the change and of the between-comuna variation in effective coverage comes from reaching people with diabetes (care coverage) versus controlling them once in care (control)?

## Difference from chapter 1
Chapter 1 models trajectories of glycaemic control among people in care and fundus screening coverage among people in care. Here the denominator is the estimated population with diabetes, so the new quantity is care coverage C and effective coverage E = C x Q. Q enters only as a component.

## Terms (Rolando, 2026-12-13)
- C: care coverage (people with diabetes under control in the PSCV / estimated people with diabetes).
- Q: glycaemic control among people in care (short: programme glycaemic control). It is the indicator called EGCC in chapter 1; that label is not used in this paper, to avoid confusion with E. Methods states the equivalence in one sentence.
- E: effective coverage = C x Q.

## Definitions (ages 15-79, December cut, 2014-2025)
- need: ENS sex x age prevalence (2016-17 microdata; 2009-10 report tables), linear 2010-2017 then flat, x INE base 2017 comuna population. Indirect: no geographic variation beyond age-sex structure (ENS 2009-10 found no significant regional differences except lower Los Lagos).
- C = in care (P4150602) / need; Q = HbA1c < 7% (P4180300) / in care; E = C x Q.

## Analyses (R/14_phc_performance.R, _targets.R section 20)
1. Descriptive comuna distributions of C, Q, E per year.
2. Exact log decomposition of the change in E (dlog E = dlog C + dlog Q), national and per comuna, 2014-2025 and 2014-2019.
3. Joint growth model: stacked negative binomial GLMM (glmmTMB), in care with offset log need and controlled with offset log in care; outcome-specific natural spline of time, COVID term (2020-2021), correlated comuna random intercepts and slopes for both outcomes, Servicio intercepts. Between-comuna variance of the E slope = var(C slope) + var(Q slope) + 2 cov.
4. Sensitivity: prevalence scenarios (flat2017, flat2010, extrap, CI bounds), fpg_only, comunas with C > 1 excluded, Servicio level.

## Specifications (joint_trajectory_specs())
primary (comuna, linear, fpg_or_dx); flat2017; flat2010; extrap; ci_low; ci_high; fpg_only (flat2017); exclude_over_need (comunas with any C > 1 dropped); servicio (Servicio-level counts, no Servicio random effect). Prototype 2026-12-13: all converged; comuna shares of E-slope variance 0.67-0.70 (C) and 0.33-0.34 (Q) across all comuna specifications. Servicio level (29 Servicios, keyed on id_servicio; Mac run): share C 1.09, Q 0.27, slope correlation -0.33, so the comuna partition does not carry over to aggregates; the 4 x 4 covariance with 29 units is fragile.

## Caveat
Baseline-slope correlations (control -0.61) include regression to the mean from noisy small-comuna baselines; do not report them as substantive findings without a reliability check.
