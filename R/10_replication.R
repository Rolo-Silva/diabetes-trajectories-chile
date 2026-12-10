# R/10_replication.R
# -------------------------------------------------------------------------
# Replication of the previous (submitted) result, to separate the effect of
# the class-to-comuna join error from the effect of the data rebuild.
#
# data/previous_run_classes.csv: comuna-year coverage and the two 4-class
# assignments as stored in the previous targets store (object
# coverage_data_with_classes), keyed by comuna code.
#
# Three class assignments per outcome (4-class cubic NRE, published
# procedure and seed):
#   previous  as stored in the previous run (joined by row position)
#   old_data  refitted here on the previous data, id = comuna code
#   new_data  the main grid model on the rebuilt data (all_named_models)
# previous vs old_data measures the join error; old_data vs new_data the
# data rebuild. Agreement uses the best matching of class labels, plus the
# adjusted Rand index.
# -------------------------------------------------------------------------

best_class_agreement <- function(a, b) {
  tab <- table(a, b)
  k <- max(dim(tab))
  m <- matrix(0, k, k); m[seq_len(nrow(tab)), seq_len(ncol(tab))] <- tab
  perms <- function(v) if (length(v) <= 1) list(v) else
    do.call(c, lapply(seq_along(v), function(i) lapply(perms(v[-i]), function(p) c(v[i], p))))
  best <- max(vapply(perms(seq_len(k)), function(p) sum(m[cbind(seq_len(k), p)]), numeric(1)))
  best / length(a)
}

adjusted_rand_index <- function(a, b) {
  tab <- table(a, b); n <- sum(tab)
  c2 <- function(x) sum(x * (x - 1) / 2)
  idx <- c2(tab); ea <- c2(rowSums(tab)); eb <- c2(colSums(tab)); tot <- n * (n - 1) / 2
  (idx - ea * eb / tot) / ((ea + eb) / 2 - ea * eb / tot)
}

make_published_replication <- function(previous_run, all_named_models, rep = 20L, maxiter = 1000L) {
  old <- previous_run
  old$id_comuna <- sprintf("%05d", as.integer(old$id_comuna))
  old$id   <- as.integer(old$id_comuna)
  old$year <- old$ano - 2011L
  old$covid2020 <- as.integer(old$ano == 2020L)
  grid <- make_model_grid(variants = "main")

  rows <- lapply(c("drsc", "dgcc"), function(o) {
    name <- paste0("4class_cubic_nre_", o, "_model")
    fit  <- fit_lcmm_task(grid[grid$model_name == name, ], list(main = old), rep = rep, maxiter = maxiter)
    prev <- unique(old[c("id", paste0("class_", o))]); names(prev)[2] <- "previous"
    stopifnot(!anyDuplicated(prev$id))
    refit <- if (is.null(fit$model)) NULL else stats::setNames(fit$model$pprob[c("id", "class")], c("id", "old_data"))
    newm  <- all_named_models[[name]]
    new   <- if (is.null(newm)) NULL else stats::setNames(newm$pprob[c("id", "class")], c("id", "new_data"))

    cmp <- function(x, y, a, b) {
      if (is.null(x) || is.null(y)) return(data.frame(comparison = paste(a, "vs", b), n = NA, agreement = NA, ari = NA))
      j <- merge(x, y, by = "id")
      data.frame(comparison = paste(a, "vs", b), n = nrow(j),
                 agreement = round(best_class_agreement(j[[a]], j[[b]]), 3),
                 ari = round(adjusted_rand_index(j[[a]], j[[b]]), 3))
    }
    cbind(outcome = o, rbind(cmp(prev, refit, "previous", "old_data"),
                             cmp(refit, new, "old_data", "new_data"),
                             cmp(prev, new, "previous", "new_data")),
          refit_error = fit$error)
  })
  do.call(rbind, rows)
}
