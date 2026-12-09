# R/08_lcmm_grid.R
# -------------------------------------------------------------------------
# The candidate-model grid of Appendix A, fitted as one targets branch per
# model so that it can run in parallel on a larger machine.
#
#   - lcmm_structures:      the nine structures A to I (Appendix A table)
#   - make_model_grid():    structure x outcome x classes, with fixed seeds
#   - fit_lcmm_task():      one model, with the published procedure
#   - collect_lcmm_fits():  named list in the published naming scheme
#   - summarise_lcmm_fits(): one row per task (status, time, BIC)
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


# -------------------------------------------------------------------------
# make_model_grid()
# One row per model. seed = 1e5 + 1000 * structure + 100 * outcome + classes,
# so every model's seed is fixed and readable. smoke = TRUE keeps structure
# A with one and two classes (four models), to test the machinery quickly.
# -------------------------------------------------------------------------

make_model_grid <- function(smoke = FALSE, max_classes = 7L) {
  grid <- expand.grid(ng = seq_len(max_classes), outcome = lcmm_outcomes, structure = names(lcmm_structures),
                      stringsAsFactors = FALSE)
  if (smoke) grid <- grid[grid$structure == "A" & grid$ng <= 2, ]
  grid$structure_name <- vapply(grid$structure, function(s) lcmm_structures[[s]]$name, character(1))
  grid$model_name <- paste0(grid$ng, "class_", grid$structure_name, "_", grid$outcome, "_model")
  grid$seed <- 1e5L + 1000L * match(grid$structure, names(lcmm_structures)) +
    100L * match(grid$outcome, lcmm_outcomes) + grid$ng
  rownames(grid) <- NULL
  grid[c("model_name", "structure", "structure_name", "outcome", "ng", "seed")]
}


# -------------------------------------------------------------------------
# fit_lcmm_task()
# Fits one row of the grid. Returns a list with the model (NULL on failure),
# its name, the error message if any, and the elapsed time.
# -------------------------------------------------------------------------

fit_lcmm_task <- function(task, data, rep = 20L, maxiter = 1000L) {
  stopifnot(nrow(task) == 1)
  st <- lcmm_structures[[task$structure]]
  ng <- task$ng
  set.seed(task$seed)
  start <- Sys.time()

  fixed_formula   <- stats::as.formula(paste0(task$outcome, " ~ ", st$fixed))
  random_formula  <- stats::as.formula(st$random)
  mixture_formula <- stats::as.formula(paste0("~ ", st$fixed))
  nwg_value       <- ng > 1 && st$nwg
  model_data      <- as.data.frame(data[!is.na(data[[task$outcome]]), c("id", "year", task$outcome)])

  result <- tryCatch({
    one_class <- lcmm::hlme(fixed = fixed_formula, random = random_formula, subject = "id",
                            ng = 1, data = model_data, verbose = FALSE)
    if (ng == 1) {
      one_class
    } else {
      # gridsearch() evaluates the hlme call in this function's frame.
      lcmm::gridsearch(
        rep = rep, maxiter = maxiter, minit = one_class,
        hlme(fixed = fixed_formula, mixture = mixture_formula, random = random_formula,
             subject = "id", ng = ng, nwg = nwg_value, data = model_data, verbose = FALSE)
      )
    }
  }, error = function(e) e)

  failed <- inherits(result, "error")
  list(
    model_name = task$model_name,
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
# -------------------------------------------------------------------------

collect_lcmm_fits <- function(fits) {
  ok <- Filter(function(f) !is.null(f$model), fits)
  stats::setNames(lapply(ok, `[[`, "model"), vapply(ok, `[[`, character(1), "model_name"))
}

summarise_lcmm_fits <- function(fits) {
  do.call(rbind, lapply(fits, function(f) {
    m <- f$model
    data.frame(
      model_name = f$model_name,
      fitted     = !is.null(m),
      conv       = if (is.null(m)) NA_integer_ else as.integer(m$conv),
      loglik     = if (is.null(m)) NA_real_ else m$loglik,
      BIC        = if (is.null(m)) NA_real_ else m$BIC,
      seed       = f$seed,
      rep        = f$rep,
      maxiter    = f$maxiter,
      minutes    = round(f$minutes, 2),
      error      = f$error,
      stringsAsFactors = FALSE
    )
  }))
}
