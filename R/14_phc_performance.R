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
# scenarios, glucose-only definition, comunas with C > 1 excluded, Servicio.
joint_trajectory_specs <- function() {
  data.frame(
    spec = c("primary", "flat2017", "flat2010", "extrap", "ci_low", "ci_high", "fpg_only",
             "exclude_over_need", "servicio"),
    scenario = c("linear", "flat2017", "flat2010", "extrap", "ci_low", "ci_high", "flat2017", "linear", "linear"),
    definition = c(rep("fpg_or_dx", 6), "fpg_only", "fpg_or_dx", "fpg_or_dx"),
    exclude_over_need = c(rep(FALSE, 7), TRUE, FALSE),
    level = c(rep("comuna", 8), "servicio"),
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
#   controlled ~ offset(log in_care)  -> log Q (rate approximation of the
#                                        binomial; Q is well below 1)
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
  f <- y ~ 0 + outcome + outcome:splines::ns(t, df = df) + outcome:covid + offset(offset) +
    (0 + care + ctrl + tc + tq | id_comuna) + (0 + care + ctrl | id_servicio)
  if (level == "servicio") f <- stats::update(f, . ~ . - (0 + care + ctrl | id_servicio))
  fit <- glmmTMB::glmmTMB(f, data = stack, family = glmmTMB::nbinom2(), dispformula = ~outcome)
  vc <- glmmTMB::VarCorr(fit)$cond$id_comuna
  slope_var <- c(care = vc["tc", "tc"], control = vc["tq", "tq"], cov2 = 2 * vc["tc", "tq"])
  list(fit = fit, level = level, scenario = scenario, definition = definition,
       exclude_over_need = exclude_over_need, n = nrow(p), units = length(unique(p$id_comuna)),
       converged = fit$fit$convergence == 0 && isTRUE(fit$sdr$pdHess),
       comuna_cov = vc, slope_variance_share = slope_var / sum(slope_var),
       slope_correlation = attr(vc, "correlation")["tc", "tq"],
       ranef = glmmTMB::ranef(fit)$cond$id_comuna)
}
