# R/11_three_step.R
# -------------------------------------------------------------------------
# Class membership and context with the maximum-likelihood three-step
# estimator (Vermunt 2010, Political Analysis 18:450-469), standard errors
# clustered by Servicio de Salud (CR1, t with G - 1 df). Ported from the
# author's scripts/review_00_helpers.R (ml3step, rrr_table) on 2026-12-10.
#
# Unlike the pseudo-class draws of R/05_multinom.R, the three-step corrects
# for classification error: the modal class is modelled through the
# classification error matrix D[s, k] = P(modal k | latent s).
#
#   - ml3step():           estimator for one posterior matrix
#   - rrr_table():         relative risk ratios with model-based and CR1 CIs
#   - make_three_step():   both outcomes x every reference class
# -------------------------------------------------------------------------

ml3step <- function(post, X, ref, cluster = NULL) {
  post <- as.matrix(post)
  n <- nrow(post); K <- ncol(post); P <- ncol(X)
  modal <- max.col(post, ties.method = "first")
  D <- sapply(seq_len(K), function(k) colSums(post[modal == k, , drop = FALSE])) / colSums(post)
  Dw <- t(D[, modal, drop = FALSE])                            # n x K: D[s, modal_i]
  nonref <- setdiff(seq_len(K), ref)

  probs <- function(theta) {
    E <- matrix(0, n, K)
    E[, nonref] <- X %*% matrix(theta, P, K - 1)
    E <- exp(E - apply(E, 1, max))
    E / rowSums(E)
  }
  negll <- function(theta) -sum(log(rowSums(probs(theta) * Dw)))
  grad <- function(theta) {
    pr <- probs(theta)
    Q <- pr * Dw / rowSums(pr * Dw)
    -as.vector(crossprod(X, (Q - pr)[, nonref, drop = FALSE]))
  }

  fit <- stats::optim(rep(0, P * (K - 1)), negll, grad, method = "BFGS", hessian = TRUE,
                      control = list(maxit = 2000, reltol = 1e-14))
  stopifnot(fit$convergence == 0)
  theta <- fit$par
  V <- solve(fit$hessian)

  pr <- probs(theta)
  Q <- pr * Dw / rowSums(pr * Dw)
  U <- do.call(cbind, lapply(nonref, function(k) (Q[, k] - pr[, k]) * X))

  V_cr1 <- NULL
  if (!is.null(cluster)) {
    G <- length(unique(cluster))
    Ug <- rowsum(U, cluster)
    V_cr1 <- (G / (G - 1)) * ((n - 1) / (n - length(theta))) * V %*% crossprod(Ug) %*% V
  }

  data.frame(
    class    = rep(nonref, each = P),
    ref      = ref,
    term     = rep(colnames(X), times = K - 1),
    estimate = theta,
    se       = sqrt(diag(V)),
    se_cr1   = if (is.null(V_cr1)) NA_real_ else sqrt(diag(V_cr1)),
    df_cr1   = if (is.null(cluster)) NA_real_ else length(unique(cluster)) - 1,
    loglik   = -fit$value,
    max_abs_score_sum = max(abs(colSums(U))),
    separated = abs(theta) > 10 | sqrt(diag(V)) > 5,         # quasi-complete separation
    row.names = NULL
  )
}

rrr_table <- function(est) {
  est$RRR    <- exp(est$estimate)
  est$lo     <- exp(est$estimate - stats::qnorm(0.975) * est$se)
  est$hi     <- exp(est$estimate + stats::qnorm(0.975) * est$se)
  est$lo_cr1 <- exp(est$estimate - stats::qt(0.975, est$df_cr1) * est$se_cr1)
  est$hi_cr1 <- exp(est$estimate + stats::qt(0.975, est$df_cr1) * est$se_cr1)
  est
}

# coverage_demographics_class: one row per comuna, keyed by id (comuna
# code), with prob*_<outcome>, scaled_idc, urbanicity, zone, id_servicio.
make_three_step <- function(coverage_demographics_class, outcomes = c("dgcc", "drsc")) {
  d <- as.data.frame(coverage_demographics_class)
  stopifnot(!anyDuplicated(d$id))
  d$urbanicity <- factor(d$urbanicity, levels = c("Mixed", "Rural", "Urban"))
  d$zone       <- factor(d$zone, levels = c("Centre", "Northern", "Southern"))
  out <- lapply(outcomes, function(o) {
    pc <- grep(paste0("^prob[0-9]+_", o, "$"), names(d), value = TRUE)
    dd <- d[stats::complete.cases(d[c(pc, "scaled_idc", "urbanicity", "zone", "id_servicio")]), ]
    X  <- stats::model.matrix(~ scaled_idc + urbanicity + zone, data = dd)
    do.call(rbind, lapply(seq_along(pc), function(r) {
      res <- rrr_table(ml3step(dd[pc], X, ref = r, cluster = dd$id_servicio))
      cbind(outcome = o, n = nrow(dd), res)
    }))
  })
  do.call(rbind, out)
}
