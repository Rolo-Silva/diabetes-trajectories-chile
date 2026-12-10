# Model selection protocol (proposal, to be fixed before the grid is run)

Status: DRAFT. Every rule below must be confirmed or changed by the author
before `tar_make()` is run on the full grid. Once confirmed, change
"DRAFT" to the date and do not edit the rules after seeing results.

## 1. Models fitted

- Appendix A grid: structures A to I x 1 to 7 classes x 2 outcomes (126).
- Pre-specified variants (`LCMM_VARIANTS`):
  - `main`: published specification (missing fundus rows counted as zero,
    lowest-quintile exclusion, no 2020 term).
  - `covid`: 2020 indicator in the fixed and class-specific parts (item 6).
  - `reporting`: DRSC among establishments that report a fundus row, so
    missing rows are missing, not zero (item 5). DRSC only.
  - `all_comunas`: no lowest-quintile exclusion (item 4).
- Binomial trajectories on counts, every comuna (items 4 and 8):
  `binomial_fits`, k = 1 to 7.

## 2. Selection of the number of classes (item 6)

Applied by `select_lcmm_models()` within each variant x outcome, in order:

1. Converged (`conv == 1`).
2. Smallest class >= `min_class_pct` of municipalities.
   Proposal: 5%. Alternative: the 20% rule used in the November audit.
   DECISION NEEDED.
3. Lowest BIC among the models left.

Entropy is reported, not used to select. 3 and 4 classes are always
reported side by side (`lcmm_class_count_comparison`), whichever is chosen.

## 3. Primary specification

Proposal: `covid` is primary for both outcomes, because 2020 is a known
shock that otherwise bends every polynomial. `main` is reported as the
published comparison. DECISION NEEDED.

For claims about DRSC trends over time, `reporting` is reported next to
the primary model, because 26% of registrants in 2011 and 3% in 2023 were
in establishments with no fundus row.

## 4. Wording rules fixed in advance (items 7 and 9)

- "Stable": absolute fitted change between 2011 and 2023 under
  5 percentage points, and no year more than 5 points from the line
  through the endpoints. Proposal; DECISION NEEDED.
- "No gradient": only if the 95% CI of the association excludes
  differences larger than a pre-set margin (proposal: RRR 0.8 to 1.25 per
  SD of IDC). Otherwise write "no evidence of a gradient".

## 5. Inference on class membership (items 8 and 10)

- Multinomial with pseudo-class draws and Rubin's rules, standard errors
  clustered by Servicio de Salud (`multinom_servicio_clustered`, CR1).
- Interaction mixed model weighted by registrants, and with a Servicio
  level (`mixed_effects_sensitivity`).
- A Vermunt three-step with clustering exists in `scripts/review_02` on
  the author's machine and is not yet in this repository.

## 6. Keys (item 2)

The subject id of every model is the comuna code (`id = as.integer(id_comuna)`).
`lcmm_class_keys` stops the pipeline if a fitted model has an id that is
not a comuna code of the data it was fitted to.
