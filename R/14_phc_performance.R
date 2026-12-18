# R/14_phc_performance.R
# -------------------------------------------------------------------------
# Primary care performance by comuna and its contribution to effective
# coverage of type 2 diabetes care (ages 15-79, 2014 onwards).
#
# Per comuna x year (REM P4, December cut; need from ENS prevalence by sex
# and age x INE base 2017 comuna population, i.e. indirect: no geographic
# variation in prevalence beyond age-sex structure):
#   care_coverage  C = in_care / need
#   control        Q = controlled / in_care        (programme glycaemic control,
#                  ages 15-79; called EGCC in chapter 1, not used here so
#                  that it is not confused with E)
#   effective      E = controlled / need = C x Q
#
# Contribution: log E = log C + log Q exactly, so the change in E between
# two years splits into a care-coverage part and a control part, per comuna
# and nationally (national E is the need-weighted mean of comuna E).
#
# Functions:
#   - read_ine_comuna_population()  INE base 2017, comuna x year x sex x band
#   - make_comuna_cascade()         REM numerators, comuna x year
#   - make_comuna_performance()     C, Q, E per comuna x year x scenario
#   - decompose_effective_change()  log decomposition between two years
# -------------------------------------------------------------------------


# INE base 2017 by comuna (2018 codes via DPA2018), sex and five-year band.
read_ine_comuna_population <- function(path, dpa_data, years, sheet = 1) {
  x <- as.data.frame(readxl::read_excel(path, sheet = sheet))
  plain <- tolower(stringi::stri_trans_general(names(x), "Latin-ASCII"))
  pop_cols <- names(x)[grepl("^poblacion ?[0-9]{4}$", plain)]
  pop_years <- as.integer(sub(".*([0-9]{4})$", "\\1", plain[match(pop_cols, names(x))]))
  if (!all(years %in% pop_years)) stop("Population years missing: ", paste(setdiff(years, pop_years), collapse = ", "), call. = FALSE)
  code <- sprintf("%05d", as.integer(x[[names(x)[plain == "comuna"][1]]]))
  map <- dpa_data[dpa_data$id_comuna != dpa_data$id_comuna2, c("id_comuna", "id_comuna2")]
  code <- ifelse(code %in% sprintf("%05d", as.integer(map$id_comuna)),
                 sprintf("%05d", as.integer(map$id_comuna2))[match(code, sprintf("%05d", as.integer(map$id_comuna)))], code)
  sex <- ifelse(as.integer(x[[names(x)[grepl("^sexo", plain)][1]]]) == 1L, "men", "women")
  age <- ine_age_lower(x[[names(x)[grepl("^grupo edad$|^edad$", plain)][1]]])
  long <- do.call(rbind, lapply(which(pop_years %in% years), function(j) {
    data.frame(year = pop_years[j], id_comuna = code, sex = sex, age = age,
               population = as.numeric(x[[pop_cols[j]]]), stringsAsFactors = FALSE)
  }))
  stats::aggregate(population ~ year + id_comuna + sex + age, data = long, FUN = sum)
}

# REM numerators per comuna x year, ages 15-79 (2014 onwards).
make_comuna_cascade <- function(est) {
  cd <- rem_p4_codes
  b <- est[est$year >= first_year_age_bands & est$code %in% cd[c("registrations", "hba1c_below_7")], ]
  b$n <- rowSums(as.matrix(b[age_cols_15_79]))
  b$measure <- ifelse(b$code == cd[["registrations"]], "in_care", "controlled")
  a <- stats::aggregate(n ~ year + id_comuna + comuna + id_region + region + id_servicio + servicio_salud + measure,
                        data = b, FUN = sum)
  w <- stats::reshape(a, idvar = c("year", "id_comuna", "comuna", "id_region", "region", "id_servicio", "servicio_salud"),
                      timevar = "measure", direction = "wide")
  names(w) <- sub("^n\\.", "", names(w))
  w$controlled[is.na(w$controlled)] <- 0
  w[w$in_care > 0, ]
}

# C, Q, E per comuna x year x prevalence scenario x definition.
make_comuna_performance <- function(comuna_cascade, prevalence_years, comuna_population) {
  pop <- comuna_population[comuna_population$age >= 15 & comuna_population$age <= 79, ]
  groups <- unique(prevalence_years[c("sex", "age_lower", "age_upper")])
  pop$age_lower_p <- NA_real_
  for (i in seq_len(nrow(groups))) {
    pop$age_lower_p[pop$sex == groups$sex[i] & pop$age >= groups$age_lower[i] & pop$age <= groups$age_upper[i]] <- groups$age_lower[i]
  }
  pg <- stats::aggregate(population ~ year + id_comuna + sex + age_lower_p, data = pop, FUN = sum)
  m <- merge(pg, prevalence_years, by.x = c("year", "sex", "age_lower_p"), by.y = c("year", "sex", "age_lower"))
  m$need <- m$population * m$prevalence
  need <- stats::aggregate(cbind(need, population) ~ year + id_comuna + scenario + definition, data = m, FUN = sum)
  out <- merge(comuna_cascade, need, by = c("year", "id_comuna"))
  missing <- setdiff(unique(comuna_cascade$id_comuna), unique(need$id_comuna))
  if (length(missing)) warning("Comunas with REM data but no INE population: ", paste(missing, collapse = ", "), call. = FALSE)
  out$care_coverage <- out$in_care / out$need
  out$control       <- out$controlled / out$in_care
  out$effective     <- out$controlled / out$need
  out$care_exceeds_need <- out$care_coverage > 1
  out[order(out$definition, out$scenario, out$id_comuna, out$year), ]
}

# Log decomposition of the change in E between years y0 and y1:
# dlog E = dlog C + dlog Q per comuna; nationally, E = sum controlled /
# sum need, decomposed the same way on the aggregated C and Q.
decompose_effective_change <- function(perf, y0, y1) {
  p <- perf[perf$year %in% c(y0, y1) & perf$controlled > 0, ]
  key <- c("id_comuna", "comuna", "id_servicio", "scenario", "definition")
  a <- p[p$year == y0, c(key, "care_coverage", "control", "effective", "need")]
  b <- p[p$year == y1, c(key, "care_coverage", "control", "effective", "need")]
  d <- merge(a, b, by = key, suffixes = c("_0", "_1"))
  d$dlog_effective <- log(d$effective_1 / d$effective_0)
  d$dlog_care      <- log(d$care_coverage_1 / d$care_coverage_0)
  d$dlog_control   <- log(d$control_1 / d$control_0)
  d$share_care     <- d$dlog_care / d$dlog_effective
  nat <- stats::aggregate(cbind(in_care, controlled, need) ~ year + scenario + definition, data = p, FUN = sum)
  nat$C <- nat$in_care / nat$need; nat$Q <- nat$controlled / nat$in_care; nat$E <- nat$controlled / nat$need
  n0 <- nat[nat$year == y0, ]; n1 <- nat[nat$year == y1, ]
  n <- merge(n0, n1, by = c("scenario", "definition"), suffixes = c("_0", "_1"))
  national <- data.frame(scenario = n$scenario, definition = n$definition, year0 = y0, year1 = y1,
                         E0 = n$E_0, E1 = n$E_1,
                         dlog_effective = log(n$E_1 / n$E_0), dlog_care = log(n$C_1 / n$C_0),
                         dlog_control = log(n$Q_1 / n$Q_0))
  list(comuna = d, national = national)
}


# Servicio-level counts with the same columns (id_comuna holds the Servicio
# name, so the model code is shared).
# Keyed on the Servicio code (id_servicio), never the name: name spellings
# differ between lookups (e.g. "Viña Del Mar Quillota" / "Viña del Mar
# Quillota") and would split one Servicio in two. Chile has 29 Servicios.
n_servicios <- 29L

check_servicios <- function(p) {
  n <- length(unique(p$id_servicio))
  names_per_code <- tapply(p$servicio_salud, p$id_servicio, function(x) length(unique(x)))
  if (n != n_servicios) stop("Expected ", n_servicios, " Servicios de Salud, found ", n, call. = FALSE)
  if (any(names_per_code > 1)) message("[phc] Servicio codes with more than one name spelling: ",
                                       paste(names(names_per_code)[names_per_code > 1], collapse = ", "))
  invisible(TRUE)
}

aggregate_to_servicio <- function(p) {
  check_servicios(p)
  a <- stats::aggregate(cbind(in_care, controlled, need) ~ year + id_servicio + scenario + definition, data = p, FUN = sum)
  a$id_comuna <- a$id_servicio
  a$care_coverage <- a$in_care / a$need; a$control <- a$controlled / a$in_care; a$effective <- a$controlled / a$need
  a
}

# Specifications fitted (decisions approved by Rolando 2026-12-13): primary
# = comuna, linear prevalence, fpg_or_dx; sensitivity = other prevalence
# scenarios, comunas with C > 1 excluded, Servicio.
joint_trajectory_specs <- function() {
  data.frame(
    spec = c("primary", "flat2017", "flat2010", "extrap", "ci_low", "ci_high",
             "exclude_over_need", "servicio"),
    scenario = c("linear", "flat2017", "flat2010", "extrap", "ci_low", "ci_high", "linear", "linear"),
    definition = "fpg_or_dx",
    exclude_over_need = c(rep(FALSE, 6), TRUE, FALSE),
    level = c(rep("comuna", 7), "servicio"),
    stringsAsFactors = FALSE
  )
}

# One row per specification: variance shares of the E slope, slope
# correlation, baseline-slope correlations, convergence.
summarise_joint_trajectories <- function(fits) {
  do.call(rbind, lapply(fits, function(j) {
    cr <- attr(j$comuna_cov, "correlation")
    data.frame(spec = j$spec, level = j$level, units = j$units, converged = j$converged,
               share_care = j$slope_variance_share[["care"]], share_control = j$slope_variance_share[["control"]],
               share_cov = j$slope_variance_share[["cov2"]], slope_correlation = j$slope_correlation,
               baseline_slope_cor_care = cr["care", "tc"], baseline_slope_cor_control = cr["ctrl", "tq"])
  }))
}

# -------------------------------------------------------------------------
# fit_joint_trajectories()
# Joint growth model of care coverage and control, comuna in Servicio.
# Stacked counts, negative binomial (log link):
#   in_care    ~ offset(log need)     -> log C
#   controlled ~ offset(log in_care)  -> log Q (modelled as a rate, the
#                                        modified-Poisson approach; keeps
#                                        log C + log Q additive but does not
#                                        bound Q below 1: see check_q_bound()
#                                        and fit_q_family_sensitivity())
# Fixed: outcome-specific natural spline of year (df) and a 2020-2021
# COVID term per outcome. Random: correlated comuna intercepts and slopes
# for both outcomes (4 x 4 covariance) and Servicio intercepts per outcome.
# The comuna slope of log E is the sum of its log C and log Q slopes, so
# var(slope E) = var(C) + var(Q) + 2 cov(C, Q) splits between-comuna
# variation in effective-coverage trajectories into the two components.
# The baseline-slope correlation partly reflects regression to the mean
# (noisy small-comuna baselines); report it as such, not as a finding.
# -------------------------------------------------------------------------

fit_joint_trajectories <- function(perf, df = 3, scenario = "linear", definition = "fpg_or_dx",
                                   exclude_over_need = FALSE, level = c("comuna", "servicio")) {
  level <- match.arg(level)
  p <- perf[perf$scenario == scenario & perf$definition == definition, ]
  if (exclude_over_need) p <- p[!p$id_comuna %in% unique(p$id_comuna[p$care_exceeds_need]), ]
  if (level == "servicio") p <- aggregate_to_servicio(p)
  p <- p[p$controlled > 0, ]
  p$t <- (p$year - 2014) / 10
  if (level == "comuna") check_servicios(p) else p$id_servicio <- p$id_comuna
  stack <- rbind(
    data.frame(p[c("id_comuna", "id_servicio", "year", "t")], outcome = "care",
               y = p$in_care, offset = log(p$need)),
    data.frame(p[c("id_comuna", "id_servicio", "year", "t")], outcome = "control",
               y = p$controlled, offset = log(p$in_care))
  )
  stack$outcome <- factor(stack$outcome, levels = c("care", "control"))
  stack$covid <- as.integer(stack$year %in% 2020:2021)
  stack$care <- as.integer(stack$outcome == "care"); stack$ctrl <- 1L - stack$care
  stack$tc <- stack$t * stack$care; stack$tq <- stack$t * stack$ctrl
  f <- eval(bquote(y ~ 0 + outcome + outcome:splines::ns(t, df = .(df)) + outcome:covid + offset(offset) +
    (0 + care + ctrl + tc + tq | id_comuna) + (0 + care + ctrl | id_servicio)))
  if (level == "servicio") f <- stats::update(f, . ~ . - (0 + care + ctrl | id_servicio))
  fit <- glmmTMB::glmmTMB(f, data = stack, family = glmmTMB::nbinom2(), dispformula = ~outcome)
  vc <- glmmTMB::VarCorr(fit)$cond$id_comuna
  slope_var <- c(care = vc["tc", "tc"], control = vc["tq", "tq"], cov2 = 2 * vc["tc", "tq"])
  list(fit = fit, level = level, scenario = scenario, definition = definition,
       exclude_over_need = exclude_over_need, n = nrow(p), units = length(unique(p$id_comuna)),
       converged = fit$fit$convergence == 0 && isTRUE(fit$sdr$pdHess),
       comuna_cov = vc, slope_variance_share = slope_var / sum(slope_var),
       slope_correlation = attr(vc, "correlation")["tc", "tq"],
       ranef = glmmTMB::ranef(fit)$cond$id_comuna, data = stack)
}

# -------------------------------------------------------------------------
# check_q_bound(): fitted Q = exp(linear predictor - log in_care) for every
# comuna-year of a joint fit (random effects included). The rate model does
# not constrain Q <= 1; this reports how close the fitted values come.
# -------------------------------------------------------------------------
check_q_bound <- function(j) {
  d <- j$data
  lp <- stats::predict(j$fit, type = "link")
  q <- exp(lp[d$outcome == "control"] - d$offset[d$outcome == "control"])
  dd <- d[d$outcome == "control", c("id_comuna", "year")]
  data.frame(spec = j$spec, comuna_years = length(q), q_fitted_max = max(q),
             q_fitted_p99 = unname(stats::quantile(q, 0.99)), q_fitted_median = stats::median(q),
             n_over_1 = sum(q > 1), max_comuna = dd$id_comuna[which.max(q)], max_year = dd$year[which.max(q)])
}

# -------------------------------------------------------------------------
# fit_q_family_sensitivity(): is the variance partition an artefact of
# modelling Q as a negative binomial rate (variance grows with the count,
# not with Q (1 - Q))? glmmTMB cannot mix families in one joint model, so
# Q is refitted alone, with the same fixed effects and comuna random
# intercept and slope (plus Servicio intercept), as
#   "nbinom_rate"  negative binomial with offset log in_care (the primary
#                  family, univariate; the reference for comparison),
#   "binomial_log" binomial with log link (log-binomial: same log scale),
#   "betabinomial_logit" beta-binomial, logit link: bounded and overdispersed
#                  like the primary model (fallback because the log-binomial
#                  rarely converges; on the cloud test it did not),
#   "binomial_logit" binomial, logit link, no overdispersion (extra-binomial
#                  noise then inflates the random slopes; shown for contrast).
# The Q slope variance of each refit replaces the primary joint model's Q
# slope variance; the C slope variance and the C-Q slope correlation are
# kept from the primary joint fit. Logit slopes are put on the log scale by
# d log Q = (1 - Q) d logit Q at the mean fitted Q (approximation). Shares
# from these refits are approximate and are a sensitivity check only.
# -------------------------------------------------------------------------
q_family_data <- function(perf, scenario = "linear", definition = "fpg_or_dx") {
  p <- perf[perf$scenario == scenario & perf$definition == definition & perf$in_care > 0, ]
  p$t <- (p$year - 2014) / 10
  p$covid <- as.integer(p$year %in% 2020:2021)
  p$not_controlled <- p$in_care - p$controlled
  p
}

q_family_fit <- function(p, family, df = 3) {
  re <- "(1 + t | id_comuna) + (1 | id_servicio)"
  tryCatch(switch(family,
    nbinom_rate = glmmTMB::glmmTMB(stats::as.formula(paste("controlled ~ splines::ns(t, df =", df, ") + covid + offset(log(in_care)) +", re)),
                                   data = p[p$controlled > 0, ], family = glmmTMB::nbinom2()),
    binomial_log = glmmTMB::glmmTMB(stats::as.formula(paste("cbind(controlled, not_controlled) ~ splines::ns(t, df =", df, ") + covid +", re)),
                                    data = p, family = stats::binomial(link = "log"),
                                    start = list(beta = c(log(sum(p$controlled) / sum(p$in_care)), rep(0, df + 1)))),
    betabinomial_logit = glmmTMB::glmmTMB(stats::as.formula(paste("cbind(controlled, not_controlled) ~ splines::ns(t, df =", df, ") + covid +", re)),
                                          data = p, family = glmmTMB::betabinomial(link = "logit")),
    binomial_logit = glmmTMB::glmmTMB(stats::as.formula(paste("cbind(controlled, not_controlled) ~ splines::ns(t, df =", df, ") + covid +", re)),
                                      data = p, family = stats::binomial(link = "logit"))),
    error = function(e) e)
}

# Shares of the E-slope variance with the Q slope variance taken from `fit`
# (log scale) and the C slope variance and C-Q correlation from the joint fit.
q_family_shares <- function(fit, p, family, joint_primary) {
  v <- glmmTMB::VarCorr(fit)$cond$id_comuna["t", "t"]
  if (family %in% c("betabinomial_logit", "binomial_logit")) {
    q_bar <- stats::weighted.mean(stats::predict(fit, type = "response"), p$in_care)
    v <- v * (1 - q_bar)^2
  }
  vc <- joint_primary$comuna_cov
  var_c <- vc["tc", "tc"]
  r <- attr(vc, "correlation")["tc", "tq"]
  parts <- c(care = var_c, control = v, cov2 = 2 * r * sqrt(var_c * v))
  c(q_slope_var_log = v, q_slope_var_ratio = v / vc["tq", "tq"], parts / sum(parts))
}

fit_q_family_sensitivity <- function(perf, joint_primary, family = c("nbinom_rate", "binomial_log", "betabinomial_logit", "binomial_logit"),
                                     df = 3, scenario = "linear", definition = "fpg_or_dx") {
  family <- match.arg(family)
  p <- q_family_data(perf, scenario, definition)
  fit <- q_family_fit(p, family, df)
  na <- data.frame(family = family, converged = FALSE, q_slope_var_log = NA_real_, q_slope_var_ratio = NA_real_,
                   share_care = NA_real_, share_control = NA_real_, share_cov = NA_real_, stringsAsFactors = FALSE)
  if (inherits(fit, "error")) return(cbind(na, note = conditionMessage(fit)))
  converged <- fit$fit$convergence == 0 && isTRUE(fit$sdr$pdHess)
  if (!converged) return(cbind(na, note = "did not converge (convergence code or non-positive-definite Hessian)"))
  sh <- q_family_shares(fit, p, family, joint_primary)
  data.frame(family = family, converged = converged, q_slope_var_log = sh[["q_slope_var_log"]],
             q_slope_var_ratio = sh[["q_slope_var_ratio"]], share_care = sh[["care"]],
             share_control = sh[["control"]], share_cov = sh[["cov2"]], note = "", stringsAsFactors = FALSE)
}

# Parametric bootstrap of one Q-family refit (prepared 2026-12-18, run only
# on Rolando's OK): counts simulated from the fitted model, refitted, shares
# recomputed. The C slope variance and C-Q correlation stay at the joint
# fit's values, so the interval reflects uncertainty in the Q slope only.
bootstrap_q_family <- function(perf, joint_primary, seeds, family = "betabinomial_logit", df = 3) {
  p <- q_family_data(perf)
  fit <- q_family_fit(p, family, df)
  if (inherits(fit, "error")) stop("Q-family fit failed: ", conditionMessage(fit), call. = FALSE)
  do.call(rbind, lapply(seeds, function(s) {
    sim <- stats::simulate(fit, nsim = 1, seed = s)[[1]]
    d <- p
    if (is.matrix(sim)) { d$controlled <- sim[, 1]; d$not_controlled <- sim[, 2] } else d$controlled <- sim
    f <- q_family_fit(d, family, df)
    ok <- !inherits(f, "error") && f$fit$convergence == 0 && isTRUE(f$sdr$pdHess)
    sh <- if (ok) q_family_shares(f, d, family, joint_primary) else
      c(q_slope_var_log = NA, q_slope_var_ratio = NA, care = NA, control = NA, cov2 = NA)
    data.frame(family = family, seed = s, converged = ok, share_care = sh[["care"]],
               share_control = sh[["control"]], share_cov = sh[["cov2"]])
  }))
}

summarise_bootstrap_q_family <- function(boot, point) {
  b <- boot[boot$converged, ]
  q <- function(x) stats::quantile(x, c(0.025, 0.975), names = FALSE)
  v <- c("share_care", "share_control", "share_cov")
  data.frame(family = point$family, quantity = v, estimate = unlist(point[v]),
             lower = sapply(v, function(x) q(b[[x]])[1]), upper = sapply(v, function(x) q(b[[x]])[2]),
             replicates = nrow(boot), converged = nrow(b), row.names = NULL)
}

# -------------------------------------------------------------------------
# bootstrap_joint(): parametric bootstrap of a joint fit (approved by
# Rolando 2026-12-15). For each seed, counts are simulated from the fitted
# model (random effects redrawn), the same model is refitted, and the
# variance shares and the C-Q slope correlation are recomputed. Percentile
# intervals come from summarise_bootstrap_joint(). Replicates that do not
# converge are kept with converged = FALSE and dropped from the intervals.
# -------------------------------------------------------------------------
bootstrap_joint <- function(j, seeds) {
  d <- j$data
  do.call(rbind, lapply(seeds, function(s) {
    d$y <- stats::simulate(j$fit, nsim = 1, seed = s)[[1]]
    fit <- tryCatch(glmmTMB::glmmTMB(stats::formula(j$fit), data = d, family = glmmTMB::nbinom2(),
                                     dispformula = ~outcome), error = function(e) NULL)
    if (is.null(fit)) {
      return(data.frame(seed = s, converged = FALSE, share_care = NA_real_, share_control = NA_real_,
                        share_cov = NA_real_, slope_correlation = NA_real_,
                        baseline_slope_cor_care = NA_real_, baseline_slope_cor_control = NA_real_))
    }
    vc <- glmmTMB::VarCorr(fit)$cond$id_comuna
    v <- c(vc["tc", "tc"], vc["tq", "tq"], 2 * vc["tc", "tq"])
    cr <- attr(vc, "correlation")
    data.frame(seed = s, converged = fit$fit$convergence == 0 && isTRUE(fit$sdr$pdHess),
               share_care = v[1] / sum(v), share_control = v[2] / sum(v), share_cov = v[3] / sum(v),
               slope_correlation = cr["tc", "tq"],
               baseline_slope_cor_care = cr["care", "tc"], baseline_slope_cor_control = cr["ctrl", "tq"])
  }))
}

summarise_bootstrap_joint <- function(boot, j) {
  b <- boot[boot$converged, ]
  q <- function(x) stats::quantile(x, c(0.025, 0.975), names = FALSE)
  est <- c(share_care = j$slope_variance_share[["care"]], share_control = j$slope_variance_share[["control"]],
           share_cov = j$slope_variance_share[["cov2"]], slope_correlation = j$slope_correlation,
           baseline_slope_cor_care = attr(j$comuna_cov, "correlation")["care", "tc"],
           baseline_slope_cor_control = attr(j$comuna_cov, "correlation")["ctrl", "tq"])
  est <- est[names(est) %in% names(boot)]
  out <- data.frame(quantity = names(est), estimate = unname(est),
                    lower = sapply(names(est), function(v) q(b[[v]])[1]),
                    upper = sapply(names(est), function(v) q(b[[v]])[2]),
                    replicates = nrow(boot), converged = nrow(b), row.names = NULL)
  # share of converged replicates in which the care share exceeds the control share
  rbind(out, data.frame(quantity = "prop_care_gt_control", estimate = mean(b$share_care > b$share_control),
                        lower = NA_real_, upper = NA_real_, replicates = nrow(boot), converged = nrow(b)))
}

# -------------------------------------------------------------------------
# effcov_panel_report(): reporting completeness of the comuna panel.
#   absent        DPA 2018 comunas (code 99999 excluded) with no comuna-year
#                 in the panel, and how many P4 rows (any code, any month)
#                 their establishments reported in the selected cut
#   missing_years comuna-years absent from an otherwise present comuna, with
#                 the P4 in-care count reported that year (0 or no rows)
#   june          Servicio-years in which the June file replaced December
# -------------------------------------------------------------------------
effcov_panel_report <- function(comuna_cascade, est, dpa_data, june, years = 2014:2025) {
  all_ids <- setdiff(unique(dpa_data$id_comuna2), "99999")
  present <- unique(comuna_cascade$id_comuna)
  absent_ids <- setdiff(all_ids, present)
  e <- est[est$year %in% years, ]
  absent <- data.frame(id_comuna = absent_ids,
                       comuna = dpa_data$comuna[match(absent_ids, dpa_data$id_comuna2)],
                       p4_rows = vapply(absent_ids, function(i) sum(e$id_comuna == i), 0L),
                       stringsAsFactors = FALSE, row.names = NULL)
  grid <- expand.grid(id_comuna = present, year = years, stringsAsFactors = FALSE)
  have <- paste(comuna_cascade$id_comuna, comuna_cascade$year)
  miss <- grid[!paste(grid$id_comuna, grid$year) %in% have, ]
  reg <- e[e$code == rem_p4_codes[["registrations"]], ]
  miss$p4_rows <- vapply(seq_len(nrow(miss)), function(k)
    sum(reg$id_comuna == miss$id_comuna[k] & reg$year == miss$year[k]), 0L)
  miss$comuna <- dpa_data$comuna[match(miss$id_comuna, dpa_data$id_comuna2)]
  june <- if (is.null(june) || !nrow(june)) june else june[june$year %in% years, ]
  list(absent = absent, missing_years = miss[order(miss$id_comuna, miss$year), ],
       comunas_per_year = stats::aggregate(id_comuna ~ year, data = comuna_cascade, FUN = function(x) length(unique(x))),
       june = june)
}
