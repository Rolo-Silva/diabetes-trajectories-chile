# R/12_resampling.R
# -------------------------------------------------------------------------
# Appendix A stability analyses, run up front as one target branch per fit
# so they can be fitted on the external machine with the grid and compared
# on the analysis machine without refitting (audit item 7).
#
# Scenarios (as in Appendix A):
#   comunas_<p>  keep a random p of municipalities (p = 90%, 80%, 70%)
#   points_<p>   remove a random p of municipality-years (5%, 10%, 15%,
#                20%); municipalities left with fewer than 2 years dropped
# Each scenario: `n_seeds` seeds (default 20; Appendix A used one), both
# outcomes, 3 and 4 classes, the published specification (main) and the
# primary LCMM specification (covid), structure C (cubic, no random
# effects) unless LCMM_RESAMPLING_STRUCTURE says otherwise.
#
# Stored per fit (small): class curves 2011-2023, posterior classes by
# comuna code, BIC, convergence. The comparison with the full-sample fit
# of the same variant, structure and classes is done afterwards:
#   rmse       per class, after the class matching that minimises it
#   maxabs     largest absolute difference of a class curve in any year
#   agreement  share of retained comunas in the same (matched) class
# Tolerance (docs/model_selection_protocol.md, approved 2026-12-10): stable if, for
# every class, median RMSE <= 0.02 and 90th percentile of maxabs <= 0.05
# across seeds, and median agreement >= 0.80.
#
# GLMM counterpart: the same scenarios for the primary GLMM, storing only
# the year x covariate coefficients.
# -------------------------------------------------------------------------

resampling_scenarios <- data.frame(
  scenario = c("comunas_90", "comunas_80", "comunas_70", "points_05", "points_10", "points_15", "points_20"),
  type     = c(rep("comunas", 3), rep("points", 4)),
  p        = c(0.90, 0.80, 0.70, 0.05, 0.10, 0.15, 0.20),
  stringsAsFactors = FALSE
)

make_resampling_grid <- function(n_seeds = 20L, structure = "C", classes = c(3L, 4L),
                                 variants = c("main", "covid")) {
  g <- expand.grid(seed_index = seq_len(n_seeds), ng = classes, outcome = lcmm_outcomes,
                   variant = variants, scenario = resampling_scenarios$scenario, stringsAsFactors = FALSE)
  g$structure <- structure
  g$covid     <- vapply(g$variant, function(v) lcmm_variants[[v]]$covid, logical(1))
  g$link      <- "linear"
  g$data      <- "main"
  g$outcome_label <- g$outcome
  g$structure_name <- lcmm_structures[[structure]]$name
  g$reference <- paste0(g$ng, "class_", g$structure_name, "_", g$outcome, "_model",
                        ifelse(g$variant == "main", "", paste0("__", g$variant)))
  g$model_name <- paste0(g$reference, "__", g$scenario, "__s", sprintf("%02d", g$seed_index))
  # resampling seed (which comunas / points) and fitting seed, both fixed
  g$seed <- 3e5L + 1000L * match(g$scenario, resampling_scenarios$scenario) + 100L * match(g$variant, names(lcmm_variants)) +
    10L * match(g$outcome, lcmm_outcomes) + g$ng + 10000L * g$seed_index
  g$resample_seed <- 20261210L + g$seed_index
  rownames(g) <- NULL
  stopifnot(!anyDuplicated(g$seed), !anyDuplicated(g$model_name))
  g
}

# Same resampling for every model with the same scenario, seed and outcome,
# so 3- and 4-class and main/covid fits see the same data.
resample_data <- function(data, task, min_years = 2L) {
  sc <- resampling_scenarios[resampling_scenarios$scenario == task$scenario, ]
  d  <- as.data.frame(data[!is.na(data[[task$outcome]]), ])
  set.seed(task$resample_seed)
  if (sc$type == "comunas") {
    ids  <- sort(unique(d$id))
    keep <- sample(ids, size = round(sc$p * length(ids)))
    d <- d[d$id %in% keep, ]
  } else {
    drop <- sample(seq_len(nrow(d)), size = floor(sc$p * nrow(d)))
    d <- d[-drop, ]
    n_years <- table(d$id)
    d <- d[d$id %in% as.integer(names(n_years)[n_years >= min_years]), ]
  }
  d
}

# Class curves on 2011-2023 (2020 indicator where the model has it).
lcmm_class_curves <- function(model) {
  nd <- data.frame(year = 0:12, covid2020 = as.integer(0:12 == 9))
  p  <- lcmm::predictY(model, newdata = nd, var.time = "year")$pred
  p  <- as.matrix(p)[, seq_len(model$ng), drop = FALSE]
  colnames(p) <- paste0("class", seq_len(model$ng))
  p
}

fit_resampling_task <- function(task, data, rep = 20L, maxiter = 1000L) {
  d   <- resample_data(data, task)
  fit <- fit_lcmm_task(task, list(main = d), rep = rep, maxiter = maxiter)
  m   <- fit$model
  list(
    model_name = task$model_name, reference = task$reference, scenario = task$scenario,
    seed_index = task$seed_index, seed = task$seed, ng = task$ng,
    n_comunas = length(unique(d$id)), n_rows = nrow(d),
    curves = if (is.null(m)) NULL else tryCatch(lcmm_class_curves(m), error = function(e) NULL),
    pprob  = if (is.null(m)) NULL else m$pprob[c("id", "class")],
    BIC = if (is.null(m)) NA_real_ else m$BIC, conv = if (is.null(m)) NA_integer_ else as.integer(m$conv),
    error = fit$error, minutes = fit$minutes
  )
}


# -------------------------------------------------------------------------
# Comparison with the full-sample reference (analysis machine)
# -------------------------------------------------------------------------

.best_curve_match <- function(run, ref) {
  k <- ncol(ref)
  perms <- function(v) if (length(v) <= 1) list(v) else
    do.call(c, lapply(seq_along(v), function(i) lapply(perms(v[-i]), function(p) c(v[i], p))))
  P <- perms(seq_len(k))
  err <- vapply(P, function(p) sum((run[, p] - ref)^2), numeric(1))
  P[[which.min(err)]]            # run class p[j] matches reference class j
}

compare_resampling <- function(resampling_fit, all_models) {
  rows <- lapply(resampling_fit, function(r) {
    ref_m <- all_models[[r$reference]]
    if (is.null(r$curves) || is.null(ref_m)) {
      return(data.frame(model_name = r$model_name, reference = r$reference, scenario = r$scenario,
                        seed_index = r$seed_index, ng = r$ng, class = NA, rmse = NA, maxabs = NA, agreement = NA,
                        conv = r$conv))
    }
    ref <- lcmm_class_curves(ref_m)
    p   <- .best_curve_match(r$curves, ref)
    run <- r$curves[, p, drop = FALSE]
    relabel <- match(r$pprob$class, p)                     # run class -> reference class
    j <- merge(data.frame(id = r$pprob$id, run = relabel), ref_m$pprob[c("id", "class")], by = "id")
    data.frame(model_name = r$model_name, reference = r$reference, scenario = r$scenario,
               seed_index = r$seed_index, ng = r$ng, class = seq_len(ncol(ref)),
               rmse = sqrt(colMeans((run - ref)^2)), maxabs = apply(abs(run - ref), 2, max),
               agreement = mean(j$run == j$class), conv = r$conv)
  })
  do.call(rbind, rows)
}

summarise_resampling <- function(comparison, rmse_tol = 0.02, maxabs_tol = 0.05, agreement_tol = 0.80) {
  x <- comparison[!is.na(comparison$rmse), ]
  s <- do.call(rbind, lapply(split(x, list(x$reference, x$scenario, x$class), drop = TRUE), function(g) {
    data.frame(reference = g$reference[1], scenario = g$scenario[1], class = g$class[1], n_seeds = nrow(g),
               median_rmse = stats::median(g$rmse), p90_maxabs = stats::quantile(g$maxabs, 0.9, names = FALSE),
               median_agreement = stats::median(g$agreement))
  }))
  s$stable <- s$median_rmse <= rmse_tol & s$p90_maxabs <= maxabs_tol & s$median_agreement >= agreement_tol
  s[order(s$reference, s$scenario, s$class), ]
}


# -------------------------------------------------------------------------
# GLMM counterpart: primary specification on resampled data, slope terms
# -------------------------------------------------------------------------

make_glmm_resampling_grid <- function(n_seeds = 20L) {
  g <- expand.grid(seed_index = seq_len(n_seeds), outcome = c("drsc", "dgcc"),
                   scenario = resampling_scenarios$scenario, stringsAsFactors = FALSE)
  g$resample_seed <- 20261210L + g$seed_index
  g$spec <- "primary"
  g$name <- paste0(g$outcome, "__primary__", g$scenario, "__s", sprintf("%02d", g$seed_index))
  g
}

fit_glmm_resampling_task <- function(task, panel) {
  # resample on comuna-years with the outcome's counts present
  def <- if (task$outcome == "drsc") "drsc_reporting" else "dgcc"
  p <- panel[!is.na(panel[[glmm_outcomes[[def]][["num"]]]]), ]
  p[[task$outcome]] <- 1
  d <- resample_data(p, task)
  fit <- fit_glmm(task, d)
  tt <- tidy_glmm(fit)
  if (is.null(tt)) return(data.frame(name = task$name, term = NA, estimate = NA, std.error = NA, error = fit$error))
  tt <- tt[grepl("year_c", tt$term), c("name", "term", "estimate", "std.error")]
  tt$error <- NA_character_
  tt
}

summarise_glmm_resampling <- function(glmm_resampling, glmm_coefficients) {
  x <- glmm_resampling[!is.na(glmm_resampling$estimate), ]
  x$outcome  <- sub("__.*", "", x$name)
  x$scenario <- sub("^[^_]+__primary__(.*)__s[0-9]+$", "\\1", x$name)
  full <- glmm_coefficients[glmm_coefficients$name %in% c("drsc__primary", "dgcc__primary"), ]
  full$outcome <- sub("__.*", "", full$name)
  s <- stats::aggregate(estimate ~ outcome + scenario + term, data = x,
                        FUN = function(v) c(median = stats::median(v), lo = stats::quantile(v, 0.05, names = FALSE),
                                            hi = stats::quantile(v, 0.95, names = FALSE)))
  s <- do.call(data.frame, s)
  merge(s, full[c("outcome", "term", "estimate")], by = c("outcome", "term"), suffixes = c("", "_full"))
}
