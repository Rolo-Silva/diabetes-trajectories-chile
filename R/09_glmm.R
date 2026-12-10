# R/09_glmm.R
# -------------------------------------------------------------------------
# Primary analysis (decisions of 2026-12-10): binomial multilevel models on
# counts, every comuna, comuna nested in Servicio de Salud.
#
#   outcome: cbind(numerator, denominator - numerator), beta-binomial
#            (the binomial variance is far below the between-comuna one)
#   time:    natural spline of year (3 df) + 2020 indicator; for glycaemic
#            control also the definition indicators (all ages before 2014,
#            2017 onwards)
#   equity:  IDC (z), urbanicity and zone, and their interactions with year
#   levels:  random intercept for Servicio; random intercept and slope for
#            comuna (codes are unique, so this is comuna nested in Servicio)
#
# The bivariate model stacks both outcomes and gives the correlation of the
# comuna intercepts and slopes of DRSC and EGCC (concordance, objective ii).
#
# Every sensitivity analysis is a named entry of glmm_specs, fitted as its
# own target branch, so the full set runs once.
#
#   - glmm_specs:              primary and sensitivity specifications
#   - make_glmm_panel():       one row per comuna-year with counts, flags and
#                              covariates
#   - fit_glmm():              one outcome, one specification
#   - fit_glmm_bivariate():    both outcomes, correlated random effects
#   - tidy_glmm(), summarise_glmm_fits(), glmm_re_correlation()
#   - make_coverage_gap_80():  distance to 80% coverage by year (replaces the
#                              published 50% threshold)
# -------------------------------------------------------------------------

# Numerator / denominator per outcome definition.
glmm_outcomes <- list(
  drsc_reporting = c(num = "drsc_reporting_num", den = "drsc_reporting_den"),  # primary: missing rows are missing
  drsc_zero      = c(num = "drsc_num",           den = "drsc_den"),            # published: missing rows are zero
  dgcc           = c(num = "dgcc_num",           den = "dgcc_den"),            # 15-79 from 2014
  dgcc_all_ages  = c(num = "dm_hg_menor7_all_ages", den = "dm")                # published definition
)

# Each specification: outcome definitions for "drsc" and "dgcc", row filter
# (an expression on the panel), random part, family.
glmm_specs <- list(
  primary              = list(),
  q1_exclusion         = list(filter = quote(in_q1_sample)),
  drsc_missing_as_zero = list(outcomes = c(drsc = "drsc_zero"), only = "drsc"),
  drsc_full_reporting  = list(filter = quote(full_reporting), only = "drsc"),
  dgcc_2017_2023       = list(filter = quote(ano >= 2017), only = "dgcc"),
  dgcc_all_ages        = list(outcomes = c(dgcc = "dgcc_all_ages"), only = "dgcc"),
  no_june_cut          = list(filter = quote(!june_cut)),
  exclude_2020_2021    = list(filter = quote(!ano %in% c(2020, 2021))),
  no_servicio_level    = list(servicio = FALSE),
  binomial_olre        = list(family = "binomial_olre")
)

glmm_spec_grid <- function(specs = glmm_specs) {
  g <- do.call(rbind, lapply(names(specs), function(s) {
    out <- if (is.null(specs[[s]]$only)) c("drsc", "dgcc") else specs[[s]]$only
    data.frame(spec = s, outcome = out, stringsAsFactors = FALSE)
  }))
  g$name <- paste(g$outcome, g$spec, sep = "__")
  g
}


# -------------------------------------------------------------------------
# make_glmm_panel()
# coverage_data_all_enriched: every comuna (no quintile exclusion) with IDC,
# urbanicity and zone. coverage_data: the published sample, used only to
# flag the quintile-exclusion sensitivity.
# -------------------------------------------------------------------------

make_glmm_panel <- function(coverage_data_all_enriched, coverage_data) {
  d <- as.data.frame(coverage_data_all_enriched)
  idc_by_comuna <- stats::aggregate(idc ~ id, data = d, FUN = mean)
  idc_by_comuna$idc_z <- as.numeric(scale(idc_by_comuna$idc))
  d <- merge(d, idc_by_comuna[c("id", "idc_z")], by = "id", all.x = TRUE)
  d$urbanicity  <- factor(d$urbanicity, levels = c("Mixed", "Rural", "Urban"))
  d$zone        <- factor(d$zone, levels = c("Centre", "Northern", "Southern"))
  d$id_servicio <- factor(d$id_servicio)
  d$id_f        <- factor(d$id)
  d$year_c      <- d$ano - 2011
  d$all_ages    <- as.integer(d$egcc_all_ages_flag)
  d$in_q1_sample <- paste(d$id, d$ano) %in% paste(coverage_data$id, coverage_data$ano)
  d[order(d$id, d$ano), ]
}


.glmm_fixed_rhs <- function(outcome_family) {
  base <- "splines::ns(year_c, df = 3) + covid2020 + idc_z + urbanicity + zone + (idc_z + urbanicity + zone):year_c"
  if (outcome_family == "dgcc") paste(base, "+ all_ages + post2017") else base
}

.glmm_counts <- function(d, def) {
  cols <- glmm_outcomes[[def]]
  d$success <- round(d[[cols[["num"]]]])
  d$failure <- round(d[[cols[["den"]]]]) - d$success
  d[!is.na(d$success) & !is.na(d$failure) & (d$success + d$failure) > 0, ]
}


# -------------------------------------------------------------------------
# fit_glmm(): one row of glmm_spec_grid()
# -------------------------------------------------------------------------

fit_glmm <- function(task, panel, specs = glmm_specs) {
  stopifnot(nrow(task) == 1)
  sp  <- specs[[task$spec]]
  out <- task$outcome
  def <- if (!is.null(sp$outcomes) && out %in% names(sp$outcomes)) sp$outcomes[[out]] else
    if (out == "drsc") "drsc_reporting" else "dgcc"

  d <- if (is.null(sp$filter)) panel else panel[eval(sp$filter, panel), ]
  d <- .glmm_counts(d, def)
  d <- d[stats::complete.cases(d[c("idc_z", "urbanicity", "zone", "id_servicio")]), ]
  d$obs <- factor(seq_len(nrow(d)))

  re <- c(if (!isFALSE(sp$servicio)) "(1 | id_servicio)", "(1 + year_c | id_f)",
          if (identical(sp$family, "binomial_olre")) "(1 | obs)")
  f <- stats::as.formula(paste("cbind(success, failure) ~", .glmm_fixed_rhs(out), "+", paste(re, collapse = " + ")))
  fam <- if (identical(sp$family, "binomial_olre")) stats::binomial() else glmmTMB::betabinomial()

  start <- Sys.time()
  m <- tryCatch(glmmTMB::glmmTMB(f, data = d, family = fam), error = function(e) e)
  failed <- inherits(m, "error")
  list(name = task$name, spec = task$spec, outcome = out, definition = def,
       n_rows = nrow(d), n_comunas = length(unique(d$id)),
       model = if (failed) NULL else m, error = if (failed) conditionMessage(m) else NA_character_,
       minutes = as.numeric(difftime(Sys.time(), start, units = "mins")))
}


# -------------------------------------------------------------------------
# fit_glmm_bivariate(): both outcomes stacked; outcome-specific fixed
# effects and dispersion; comuna random intercepts and slopes of both
# outcomes in one 4 x 4 covariance matrix; Servicio intercepts correlated.
# -------------------------------------------------------------------------

fit_glmm_bivariate <- function(panel, filter = NULL) {
  d <- if (is.null(filter)) panel else panel[eval(filter, panel), ]
  d <- d[stats::complete.cases(d[c("idc_z", "urbanicity", "zone", "id_servicio")]), ]
  long <- rbind(
    transform(.glmm_counts(d, "drsc_reporting"), outcome = "drsc"),
    transform(.glmm_counts(d, "dgcc"),           outcome = "dgcc")
  )
  long$outcome <- factor(long$outcome, levels = c("drsc", "dgcc"))
  long$dgcc_all_ages <- long$all_ages * (long$outcome == "dgcc")
  long$dgcc_post2017 <- long$post2017 * (long$outcome == "dgcc")
  f <- cbind(success, failure) ~ 0 + outcome +
    outcome:(splines::ns(year_c, df = 3) + covid2020 + idc_z + urbanicity + zone + (idc_z + urbanicity + zone):year_c) +
    dgcc_all_ages + dgcc_post2017 +
    (0 + outcome | id_servicio) + (0 + outcome + outcome:year_c | id_f)
  start <- Sys.time()
  m <- tryCatch(glmmTMB::glmmTMB(f, dispformula = ~ outcome, data = long, family = glmmTMB::betabinomial()),
                error = function(e) e)
  failed <- inherits(m, "error")
  list(model = if (failed) NULL else m, error = if (failed) conditionMessage(m) else NA_character_,
       n_rows = nrow(long), minutes = as.numeric(difftime(Sys.time(), start, units = "mins")))
}


# -------------------------------------------------------------------------
# Summaries
# -------------------------------------------------------------------------

tidy_glmm <- function(fit) {
  if (is.null(fit$model)) return(NULL)
  cf <- as.data.frame(summary(fit$model)$coefficients$cond)
  z  <- stats::qnorm(0.975)
  data.frame(name = if (is.null(fit$name)) "bivariate" else fit$name,
             term = rownames(cf), estimate = cf[, 1], std.error = cf[, 2], p.value = cf[, 4],
             conf.low = cf[, 1] - z * cf[, 2], conf.high = cf[, 1] + z * cf[, 2],
             odds_ratio = exp(cf[, 1]), row.names = NULL)
}

summarise_glmm_fits <- function(fits) {
  do.call(rbind, lapply(fits, function(f) {
    m <- f$model
    data.frame(name = f$name, spec = f$spec, outcome = f$outcome, definition = f$definition,
               n_rows = f$n_rows, n_comunas = f$n_comunas, fitted = !is.null(m),
               converged = if (is.null(m)) NA else isTRUE(m$sdr$pdHess),
               AIC = if (is.null(m)) NA_real_ else stats::AIC(m),
               minutes = round(f$minutes, 2), error = f$error)
  }))
}

# Slope terms (year x covariate) across specifications, one row per term.
compare_glmm_specs <- function(fits) {
  x <- do.call(rbind, lapply(fits, tidy_glmm))
  x <- x[grepl("year_c:|:year_c", x$term), ]
  x$spec    <- sub(".*__", "", x$name)
  x$outcome <- sub("__.*", "", x$name)
  x$or_ci   <- sprintf("%.3f (%.3f, %.3f)", exp(x$estimate), exp(x$conf.low), exp(x$conf.high))
  stats::reshape(x[c("outcome", "term", "spec", "or_ci")], idvar = c("outcome", "term"),
                 timevar = "spec", direction = "wide", sep = "__")
}

# Correlations of the comuna random effects (bivariate model).
glmm_re_correlation <- function(fit) {
  if (is.null(fit$model)) return(NULL)
  vc <- glmmTMB::VarCorr(fit$model)$cond
  list(comuna = attr(vc$id_f, "correlation"), servicio = attr(vc$id_servicio, "correlation"),
       comuna_sd = attr(vc$id_f, "stddev"), servicio_sd = attr(vc$id_servicio, "stddev"))
}


# -------------------------------------------------------------------------
# make_coverage_gap_80()
# Distance to 80% coverage, by year and outcome: national pooled coverage,
# share of comunas at or above 80%, mean and median shortfall (points).
# -------------------------------------------------------------------------

make_coverage_gap_80 <- function(panel, target = 0.8) {
  defs <- c(drsc = "drsc_reporting", drsc_zero = "drsc_zero", dgcc = "dgcc")
  do.call(rbind, lapply(names(defs), function(o) {
    d <- .glmm_counts(panel, defs[[o]])
    d$cov <- d$success / (d$success + d$failure)
    do.call(rbind, lapply(split(d, d$ano), function(g) {
      gap <- pmax(target - g$cov, 0) * 100
      data.frame(outcome = o, ano = g$ano[1], n_comunas = nrow(g),
                 national_pct = round(100 * sum(g$success) / sum(g$success + g$failure), 1),
                 pct_comunas_at_target = round(100 * mean(g$cov >= target), 1),
                 mean_gap_points = round(mean(gap), 1), median_gap_points = round(stats::median(gap), 1))
    }))
  }))
}
