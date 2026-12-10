# R/08_lcmm_grid.R
# -------------------------------------------------------------------------
# The candidate-model grid of Appendix A, fitted as one targets branch per
# model so that it can run in parallel on a larger machine.
#
#   - lcmm_structures:      the nine structures A to I (Appendix A table)
#   - lcmm_variants:        main analysis and pre-specified sensitivity runs
#   - make_model_grid():    variant x structure x outcome x classes, fixed seeds
#   - fit_lcmm_task():      one model, with the published procedure
#   - collect_lcmm_fits():  named list in the published naming scheme
#   - summarise_lcmm_fits(): one row per task (status, time, BIC, entropy,
#                            smallest class)
#   - compare_class_counts(): 3 vs 4 classes side by side per structure
#   - select_lcmm_models(): applies the pre-specified selection rules
#   - check_class_keys():   fitted subject ids must be comuna codes present
#                            in the data the model was fitted to
#
# The published procedure (scripts/fit_models.R, removed): hlme with
# subject "id"; for two or more classes, gridsearch with `rep` random
# departures and `maxiter` iterations from the one-class model of the same
# structure. Each model gets its own fixed seed, so a single model can be
# refitted and reproduced on its own.
# -------------------------------------------------------------------------

lcmm_structures <- list(
  A = list(name = "linear_nre_homocedastic",       fixed = "1 + year",                        random = "~ -1",       nwg = FALSE),
  B = list(name = "quadratic_nre",                 fixed = "1 + year + I(year^2)",             random = "~ -1",       nwg = FALSE),
  C = list(name = "cubic_nre",                     fixed = "1 + year + I(year^2) + I(year^3)", random = "~ -1",       nwg = FALSE),
  D = list(name = "linear_random_intercept",       fixed = "1 + year",                        random = "~ 1",        nwg = FALSE),
  E = list(name = "linear_random_intercept_slope", fixed = "1 + year",                        random = "~ 1 + year", nwg = FALSE),
  F = list(name = "quadratic_random_effects",      fixed = "1 + year + I(year^2)",             random = "~ 1 + year", nwg = FALSE),
  G = list(name = "quadratic_random_effects_prop", fixed = "1 + year + I(year^2)",             random = "~ 1 + year", nwg = TRUE),
  H = list(name = "cubic_random_effects",          fixed = "1 + year + I(year^2) + I(year^3)", random = "~ 1 + year", nwg = FALSE),
  I = list(name = "cubic_random_effects_prop",     fixed = "1 + year + I(year^2) + I(year^3)", random = "~ 1 + year", nwg = TRUE)
)

lcmm_outcomes <- c("drsc", "dgcc")

# Variants. "main" reproduces the published specification and keeps the
# published model names. The others carry the suffix "__<variant>":
#   covid       2020 indicator in the fixed and class-specific parts (item 6)
#   reporting   DRSC among establishments that report fundus rows, i.e.
#               missing rows treated as missing, not zero (item 5)
#   all_comunas no lowest-quintile exclusion (item 4)
#   beta_link   lcmm() with a beta link instead of hlme() (bounded outcome,
#               non-Gaussian errors; review plan step 4)
# `data` names the element of the data list passed to fit_lcmm_task().
# LCMM is descriptive since 2026-12-10; the primary analysis is R/09_glmm.R.
# Run in tiers (LCMM_VARIANTS): 1 = main; 2 = covid, reporting, all_comunas;
# 3 = beta_link.
lcmm_tiers <- list(`1` = "main", `2` = c("covid", "reporting", "all_comunas"), `3` = "beta_link")
lcmm_variants <- list(
  main        = list(data = "main",        outcomes = c(drsc = "drsc", dgcc = "dgcc"), covid = FALSE, link = "linear"),
  covid       = list(data = "main",        outcomes = c(drsc = "drsc", dgcc = "dgcc"), covid = TRUE,  link = "linear"),
  reporting   = list(data = "main",        outcomes = c(drsc = "drsc_reporting"),      covid = FALSE, link = "linear"),
  all_comunas = list(data = "all_comunas", outcomes = c(drsc = "drsc", dgcc = "dgcc"), covid = FALSE, link = "linear"),
  beta_link   = list(data = "main",        outcomes = c(drsc = "drsc", dgcc = "dgcc"), covid = FALSE, link = "beta")
)


# -------------------------------------------------------------------------
# make_model_grid()
# One row per model. seed = 1e5 + 10000 * (variant - 1) + 1000 * structure
# + 100 * outcome + classes, so every seed is fixed and readable, and the
# main variant keeps the seeds of the first version of this grid.
# smoke = TRUE keeps structure A with one and two classes.
# -------------------------------------------------------------------------

make_model_grid <- function(smoke = FALSE, max_classes = 7L, variants = "main") {
  stopifnot(all(variants %in% names(lcmm_variants)))
  grid <- do.call(rbind, lapply(variants, function(v) {
    vo <- lcmm_variants[[v]]$outcomes
    g <- expand.grid(ng = seq_len(max_classes), outcome_label = names(vo), structure = names(lcmm_structures),
                     stringsAsFactors = FALSE)
    g$variant <- v
    g$outcome <- unname(vo[g$outcome_label])
    g$data    <- lcmm_variants[[v]]$data
    g$covid   <- lcmm_variants[[v]]$covid
    g$link    <- lcmm_variants[[v]]$link
    g
  }))
  # smoke: structure A with 1-2 classes tests the machinery; the one-class
  # structure I models (no gridsearch, ~3 s each before) time this machine.
  # 4-class structure C (the published model, full gridsearch) is timed
  # directly, since the stability analyses refit it 1,120 times.
  if (smoke) grid <- grid[(grid$structure == "A" & grid$ng <= 2) | (grid$structure == "I" & grid$ng == 1) |
                          (grid$structure == "C" & grid$ng == 4 & grid$variant == "main"), ]
  grid$structure_name <- vapply(grid$structure, function(s) lcmm_structures[[s]]$name, character(1))
  grid$model_name <- paste0(grid$ng, "class_", grid$structure_name, "_", grid$outcome_label, "_model",
                            ifelse(grid$variant == "main", "", paste0("__", grid$variant)))
  grid$seed <- 1e5L + 10000L * (match(grid$variant, names(lcmm_variants)) - 1L) +
    1000L * match(grid$structure, names(lcmm_structures)) +
    100L * match(grid$outcome_label, lcmm_outcomes) + grid$ng
  # Longest models first (proportional-variance structures G and I, many
  # classes), so that parallel workers do not wait on one slow model at the
  # end. The order does not change any seed or result.
  slow <- vapply(grid$structure, function(s) lcmm_structures[[s]]$nwg, logical(1))
  grid <- grid[order(!slow, -grid$ng, grid$variant != "main"), ]
  rownames(grid) <- NULL
  stopifnot(!anyDuplicated(grid$model_name), !anyDuplicated(grid$seed))
  grid[c("model_name", "variant", "structure", "structure_name", "outcome_label", "outcome", "data", "covid", "link", "ng", "seed")]
}


# -------------------------------------------------------------------------
# fit_lcmm_task()
# Fits one row of the grid. `data` is a named list of data frames (see
# lcmm_variants$*$data). Returns a list with the model (NULL on failure),
# its name and variant, the error message if any, and the elapsed time.
# -------------------------------------------------------------------------

fit_lcmm_task <- function(task, data, rep = 20L, maxiter = 1000L) {
  stopifnot(nrow(task) == 1)
  if (is.data.frame(data)) data <- list(main = data)
  data <- data[[task$data]]
  st <- lcmm_structures[[task$structure]]
  ng <- task$ng
  set.seed(task$seed)
  start <- Sys.time()

  rhs             <- paste0(st$fixed, if (isTRUE(task$covid)) " + covid2020" else "")
  fixed_formula   <- stats::as.formula(paste0(task$outcome, " ~ ", rhs))
  random_formula  <- stats::as.formula(st$random)
  mixture_formula <- stats::as.formula(paste0("~ ", rhs))
  nwg_value       <- ng > 1 && st$nwg
  model_data      <- as.data.frame(data[!is.na(data[[task$outcome]]), c("id", "year", "covid2020", task$outcome)])

  link <- if (is.null(task$link)) "linear" else task$link
  result <- tryCatch({
    if (link == "linear") {
      one_class <- lcmm::hlme(fixed = fixed_formula, random = random_formula, subject = "id",
                              ng = 1, data = model_data, verbose = FALSE)
      if (ng == 1) {
        one_class
      } else {
        # gridsearch() evaluates the call in this function's frame.
        lcmm::gridsearch(
          rep = rep, maxiter = maxiter, minit = one_class,
          hlme(fixed = fixed_formula, mixture = mixture_formula, random = random_formula,
               subject = "id", ng = ng, nwg = nwg_value, data = model_data, verbose = FALSE)
        )
      }
    } else {
      one_class <- lcmm::lcmm(fixed = fixed_formula, random = random_formula, subject = "id",
                              ng = 1, link = link, data = model_data, verbose = FALSE)
      if (ng == 1) {
        one_class
      } else {
        lcmm::gridsearch(
          rep = rep, maxiter = maxiter, minit = one_class,
          lcmm(fixed = fixed_formula, mixture = mixture_formula, random = random_formula,
               subject = "id", ng = ng, nwg = nwg_value, link = link, data = model_data, verbose = FALSE)
        )
      }
    }
  }, error = function(e) e)

  failed <- inherits(result, "error")
  if (!failed) {
    # Store the formulas and data in the call itself: downstream code calls
    # eval(model$call$data), which must not depend on this function's frame.
    result$call$fixed   <- fixed_formula
    result$call$random  <- random_formula
    result$call$mixture <- if (ng > 1) mixture_formula else NULL
    result$call$data    <- model_data
  }
  list(
    model_name = task$model_name,
    variant    = task$variant,
    data       = task$data,
    model      = if (failed) NULL else result,
    error      = if (failed) conditionMessage(result) else NA_character_,
    seed       = task$seed,
    rep        = rep,
    maxiter    = maxiter,
    minutes    = as.numeric(difftime(Sys.time(), start, units = "mins"))
  )
}


# -------------------------------------------------------------------------
# collect_lcmm_fits() / summarise_lcmm_fits()
# collect_lcmm_fits(variant = "main") returns the published-name models used
# by the downstream targets; variant = NULL returns every fitted model.
# -------------------------------------------------------------------------

collect_lcmm_fits <- function(fits, variant = "main") {
  ok <- Filter(function(f) !is.null(f$model) && (is.null(variant) || f$variant %in% variant), fits)
  out <- stats::setNames(lapply(ok, `[[`, "model"), vapply(ok, `[[`, character(1), "model_name"))
  # grouped by variant, structure and outcome, classes ascending (the grid
  # runs longest models first; the adequacy table needs k after k - 1)
  nm <- names(out)
  out[order(sub("^[0-9]+class_", "", nm), as.integer(sub("class_.*", "", nm)))]
}

# Relative entropy (1 = perfect separation) and smallest class share, from
# the posterior probabilities.
lcmm_class_diagnostics <- function(model) {
  pp <- model$pprob
  if (is.null(pp) || model$ng < 2) return(c(entropy = NA_real_, min_class_pct = 100))
  p <- as.matrix(pp[, grep("^prob", names(pp)), drop = FALSE])
  p <- pmax(p, 1e-12)
  ent <- 1 - sum(-p * log(p)) / (nrow(p) * log(ncol(p)))
  c(entropy = ent, min_class_pct = 100 * min(tabulate(pp$class, nbins = model$ng)) / nrow(pp))
}

summarise_lcmm_fits <- function(fits) {
  do.call(rbind, lapply(fits, function(f) {
    m <- f$model
    d <- if (is.null(m)) c(entropy = NA_real_, min_class_pct = NA_real_) else lcmm_class_diagnostics(m)
    data.frame(
      model_name    = f$model_name,
      variant       = if (is.null(f$variant)) "main" else f$variant,
      fitted        = !is.null(m),
      ng            = if (is.null(m)) NA_integer_ else as.integer(m$ng),
      conv          = if (is.null(m)) NA_integer_ else as.integer(m$conv),
      loglik        = if (is.null(m)) NA_real_ else m$loglik,
      BIC           = if (is.null(m)) NA_real_ else m$BIC,
      entropy       = round(unname(d["entropy"]), 3),
      min_class_pct = round(unname(d["min_class_pct"]), 1),
      seed          = f$seed,
      rep           = f$rep,
      maxiter       = f$maxiter,
      minutes       = round(f$minutes, 2),
      error         = f$error,
      stringsAsFactors = FALSE
    )
  }))
}


# -------------------------------------------------------------------------
# compare_class_counts()
# For every variant x structure x outcome, the k-class and (k+1)-class fits
# side by side (default 3 vs 4), so neither is reported alone.
# -------------------------------------------------------------------------

compare_class_counts <- function(lcmm_fit_log, model_grid, classes = c(3L, 4L)) {
  x <- merge(model_grid[c("model_name", "structure", "outcome_label")], lcmm_fit_log, by = "model_name")
  x <- x[x$ng %in% classes, c("variant", "structure", "outcome_label", "ng", "conv", "BIC", "entropy", "min_class_pct")]
  w <- stats::reshape(x, idvar = c("variant", "structure", "outcome_label"), timevar = "ng", direction = "wide", sep = "_k")
  w$delta_BIC <- w[[paste0("BIC_k", classes[2])]] - w[[paste0("BIC_k", classes[1])]]
  w[order(w$variant, w$outcome_label, w$structure), ]
}


# -------------------------------------------------------------------------
# select_lcmm_models()
# Applies the selection rules fixed in docs/model_selection_protocol.md,
# in this order, within each variant x outcome:
#   1. converged (conv == 1)
#   2. smallest class >= min_class_pct of municipalities
#   3. lowest BIC among the models left
# Entropy is reported, not used to select. The defaults are the proposal in
# the protocol and must be confirmed before the grid is run.
# -------------------------------------------------------------------------

select_lcmm_models <- function(lcmm_fit_log, model_grid, min_class_pct = 5) {
  x <- merge(model_grid[c("model_name", "structure", "outcome_label")], lcmm_fit_log, by = "model_name")
  x$eligible <- x$fitted & !is.na(x$conv) & x$conv == 1 & x$min_class_pct >= min_class_pct
  out <- lapply(split(x, list(x$variant, x$outcome_label), drop = TRUE), function(g) {
    e <- g[g$eligible, ]
    if (!nrow(e)) return(NULL)
    e[which.min(e$BIC), c("variant", "outcome_label", "model_name", "structure", "ng", "BIC", "entropy", "min_class_pct")]
  })
  do.call(rbind, out)
}


# -------------------------------------------------------------------------
# check_class_keys()
# Item 2 of the November audit: classes were once joined to municipalities
# by row position from an older data version. Here the subject id is the
# comuna code (see make_coverage_data), and this check stops the pipeline
# if any fitted model has an id that is not a comuna code in the data it
# was fitted to, or misses one that it should have.
# -------------------------------------------------------------------------

check_class_keys <- function(lcmm_fit, data) {
  if (is.data.frame(data)) data <- list(main = data)
  for (d in data) {
    stopifnot(identical(d$id, as.integer(d$id_comuna)), !anyDuplicated(d[c("id", "ano")]))
  }
  rows <- lapply(Filter(function(f) !is.null(f$model), lcmm_fit), function(f) {
    d   <- data[[if (is.null(f$data)) "main" else f$data]]
    y   <- f$model$call$fixed
    out <- all.vars(if (is.call(y) || inherits(y, "formula")) y else stats::as.formula(y))[1]
    ids_model <- f$model$pprob$id
    ids_data  <- unique(d$id[!is.na(d[[out]])])
    data.frame(model_name = f$model_name, n_ids = length(ids_model),
               unknown = sum(!ids_model %in% ids_data), missing = sum(!ids_data %in% ids_model))
  })
  res <- do.call(rbind, rows)
  if (!is.null(res) && any(res$unknown > 0 | res$missing > 0)) {
    stop("class ids do not match comuna codes for: ",
         paste(res$model_name[res$unknown > 0 | res$missing > 0], collapse = ", "))
  }
  res
}


# -------------------------------------------------------------------------
# Fit on one machine, analyse on another
# export_lcmm_fit(): writes one fitted task (the list fit_lcmm_task()
#   returns) to <dir>/<model_name>.rds. Returns the path.
# import_lcmm_task(): reads it back for a grid row, so lcmm_fit and every
#   downstream target run unchanged on the analysis machine without
#   refitting. Stops if the file is missing or its seed differs.
# -------------------------------------------------------------------------

export_lcmm_fit <- function(fit, dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(dir, paste0(fit$model_name, ".rds"))
  saveRDS(fit, path, compress = "xz")
  path
}

import_lcmm_task <- function(task, dir) {
  stopifnot(nrow(task) == 1)
  path <- file.path(dir, paste0(task$model_name, ".rds"))
  if (!file.exists(path)) stop("no exported fit for ", task$model_name, " in ", dir)
  fit <- readRDS(path)
  stopifnot(identical(fit$model_name, task$model_name), identical(as.integer(fit$seed), as.integer(task$seed)))
  fit
}


# -------------------------------------------------------------------------
# estimate_lcmm_runtime()
# data/previous_lcmm_runtimes.csv: final-fit run time (lcmm $runtime) and
# iterations of each main-grid model in the previous run. Seconds per
# iteration come from there. Machine speed: smoke-test minutes of the
# one-class structure I models (no gridsearch) against their previous time.
# Each model with 2+ classes costs rep departures of up to `maxiter`
# iterations plus the final fit, so two figures are given:
#   typical: departures stop after `typical_iter` iterations
#   worst:   every departure runs to maxiter
# Variants take the time of the main model with the same structure,
# outcome and classes (x beta_factor for the beta link, an assumption).
# Wall time: longest-first on `workers` cores, never below the longest model.
# -------------------------------------------------------------------------

estimate_lcmm_runtime <- function(smoke_log, previous, grid, workers = 1L, rep = 20L, maxiter = 1000L,
                                  typical_iter = 100L, beta_factor = 3) {
  cal <- merge(smoke_log[c("model_name", "minutes")], previous, by = "model_name")
  cal <- cal[grepl("^1class_cubic_random_effects_prop", cal$model_name) & cal$minutes > 0, ]
  speed <- if (nrow(cal)) stats::median(60 * cal$minutes / cal$runtime_sec) else NA_real_
  if (is.na(speed)) { warning("no calibration model in the smoke log; assuming the previous machine's speed"); speed <- 1 }

  base <- sub("__.*$", "", grid$model_name)
  spi  <- (previous$runtime_sec / pmax(previous$niter, 1))[match(base, previous$model_name)]
  spi[is.na(spi)] <- stats::median(previous$runtime_sec / pmax(previous$niter, 1))
  mult <- speed * ifelse(grid$link == "beta", beta_factor, 1)
  iter_typical <- ifelse(grid$ng == 1, 50, rep * typical_iter + 100)
  iter_worst   <- ifelse(grid$ng == 1, 500, rep * maxiter + 500)
  # models timed in the smoke test (same structure, outcome, classes) are
  # used as measured, for both scenarios
  measured <- smoke_log$minutes[match(sub("__.*$", "", grid$model_name), smoke_log$model_name)] / 60

  wall <- function(h) { load <- numeric(workers); for (x in sort(h, decreasing = TRUE)) { i <- which.min(load); load[i] <- load[i] + x }; max(load) }
  one <- function(iter, label) {
    h <- mult * spi * iter / 3600
    h[!is.na(measured)] <- measured[!is.na(measured)]
    data.frame(scenario = label, models = nrow(grid), workers = workers, speed_vs_previous = round(speed, 2),
               cpu_hours = round(sum(h), 1), longest_model_hours = round(max(h), 1), wall_hours = round(wall(h), 1))
  }
  rbind(one(iter_typical, paste0("departures stop at ", typical_iter, " iterations")),
        one(iter_worst, paste0("every departure runs to ", maxiter, " iterations")))
}
