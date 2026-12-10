# R/09_binomial_trajectories.R
# -------------------------------------------------------------------------
# Sensitivity analysis for items 4 and 8 of the November audit: group-based
# trajectory models on counts rather than Gaussian proportions.
#
# Each municipality-year contributes cbind(numerator, denominator -
# numerator), so a comuna with 20 registrants weighs less than one with
# 20,000, and no lowest-quintile exclusion is needed. Fitted on
# coverage_data_all_years (every comuna). Model: binomial mixture of
# regressions (flexmix), subject = comuna code, cubic in year, optional
# 2020 indicator, k = 1..7, `nrep` EM starts per k, fixed seed per k.
#
# Caveat: with large denominators the binomial variance is far below the
# between-comuna variance, so BIC tends to keep falling with k. Read the
# class shapes and sizes against the Gaussian grid; do not choose k from
# this BIC alone.
#
#   - binomial_outcomes:          numerator / denominator columns
#   - fit_binomial_trajectories(): one outcome, k = 1..max_classes
#   - summarise_binomial_fits():  k, logLik, BIC, entropy, smallest class
#   - binomial_classes():         class per comuna code, for the chosen k
# -------------------------------------------------------------------------

binomial_outcomes <- list(
  drsc           = c(num = "drsc_num",           den = "drsc_den"),
  dgcc           = c(num = "dgcc_num",           den = "dgcc_den"),
  drsc_reporting = c(num = "drsc_reporting_num", den = "drsc_reporting_den")
)


fit_binomial_trajectories <- function(data, outcome, max_classes = 7L, nrep = 10L, covid = TRUE,
                                      seed = 20261210L) {
  cols <- binomial_outcomes[[outcome]]
  d <- as.data.frame(data[!is.na(data[[cols[["num"]]]]) & !is.na(data[[cols[["den"]]]]) & data[[cols[["den"]]]] > 0,
                          c("id", "year", "covid2020", cols)])
  d$success <- round(d[[cols[["num"]]]])
  d$failure <- round(d[[cols[["den"]]]]) - d$success
  rhs <- paste0("year + I(year^2) + I(year^3)", if (covid) " + covid2020" else "")
  f <- stats::as.formula(paste0("cbind(success, failure) ~ ", rhs, " | id"))

  fits <- lapply(seq_len(max_classes), function(k) {
    set.seed(seed + k)
    best <- NULL
    for (r in seq_len(if (k == 1) 1L else nrep)) {
      m <- tryCatch(
        flexmix::flexmix(f, data = d, k = k, model = flexmix::FLXMRglm(family = "binomial"),
                         control = list(iter.max = 500, minprior = 0)),
        error = function(e) NULL
      )
      if (!is.null(m) && (is.null(best) || m@logLik > best@logLik)) best <- m
    }
    best
  })
  names(fits) <- paste0(seq_len(max_classes), "class_binomial_", outcome)
  attr(fits, "data") <- d
  fits
}


summarise_binomial_fits <- function(fits) {
  do.call(rbind, lapply(names(fits), function(n) {
    m <- fits[[n]]
    if (is.null(m)) return(data.frame(model_name = n, k = NA, logLik = NA, BIC = NA, entropy = NA, min_class_pct = NA))
    p <- pmax(flexmix::posterior(m), 1e-12)
    # posterior() is per row; one row per comuna is enough (constant within id).
    first <- !duplicated(attr(fits, "data")$id)
    p <- p[first, , drop = FALSE]
    k <- ncol(p)
    cl <- max.col(p)
    data.frame(
      model_name    = n,
      k             = k,
      logLik        = m@logLik,
      BIC           = -2 * m@logLik + m@df * log(nrow(attr(fits, "data"))),
      entropy       = if (k == 1) NA_real_ else round(1 - sum(-p * log(p)) / (nrow(p) * log(k)), 3),
      min_class_pct = round(100 * min(tabulate(cl, nbins = k)) / nrow(p), 1)
    )
  }))
}


binomial_classes <- function(fits, k) {
  m <- fits[[k]]
  d <- attr(fits, "data")
  first <- !duplicated(d$id)
  p <- flexmix::posterior(m)[first, , drop = FALSE]
  colnames(p) <- paste0("prob", seq_len(ncol(p)))
  data.frame(id = d$id[first], class = max.col(p), p)
}
