# R/13_effective_coverage.R
# -------------------------------------------------------------------------
# Effective coverage of type 2 diabetes care, national and regional, as
# context for chapter 1. Not computed below region: the ENS is not
# representative for Servicios or comunas.
#
#   effective coverage = people with diabetes at HbA1c target in the public
#                        programme (REM P4, December cut) / estimated people
#                        with diabetes (ENS prevalence x population)
#
# Cascade per region and year (ages 15-79, 2014 onwards):
#   need        estimated people with diabetes (ENS age-sex prevalence x
#               population, INE total or FONASA beneficiaries)
#   in_care     people with diabetes under control in the PSCV (P4150602)
#   controlled  in_care with HbA1c < 7% (P4180300, ages 15-79)
#
# Ages 15-79 are the primary scope: from 2017 the HbA1c < 7% row excludes
# people aged 80+ (who move to P4200200, HbA1c < 8%), and the age columns
# exist only from 2014. 2011-2013 use all ages (flagged). A secondary
# all-ages "programme target" numerator (< 7%, and < 8% at 80+ from 2017)
# is also kept.
#
# Inputs other than REM (local copies; see RUNNING.md, section 7):
#   - ENS 2009-10 and ENS 2016-17 microdata (.sav, epi.minsal.cl)
#   - INE estimates and projections base 2017 by comuna, sex and five-year
#     age group, 2002-2035 (primary); INE base 2024, national by single age
#     (sensitivity)
#   - optional: FONASA beneficiaries by region, sex and age group
#
# Functions:
#   - p4_age_columns()             age-band columns of P4 (2014 onwards)
#   - make_p4_region_cascade()     REM numerators by region x year x band
#   - read_ens_published()         published ENS age-group prevalence
#   - read_ens_2017()              ENS 2016-17 microdata, harmonised
#   - estimate_ens_prevalence()    age-sex prevalence from ENS microdata
#   - estimate_ens_cascade()       ENS care cascade (aware, treated, HbA1c)
#   - read_ens_2010()              ENS 2009-10 microdata, harmonised
#   - estimate_hba1c_shift()       HbA1c difference between the two surveys
#   - interpolate_prevalence()     prevalence for each year (scenarios)
#   - read_ine_population()        INE base 2017, region x year x band
#   - read_ine_national_2024()     INE base 2024, national x year x band
#   - make_effective_coverage()    cascade and coverage, national + region
# -------------------------------------------------------------------------


# -------------------------------------------------------------------------
# p4_age_columns()
# P4 age bands 2014 onwards: cols 4-31 are 14 five-year bands from 15-19 to
# 80+, men in even and women in odd columns (col04 men 15-19, col05 women
# 15-19, ..., col30 men 80+, col31 women 80+). Checked: the bands sum to
# col01; P4200200 (HbA1c < 8%, 80+) has its counts only in cols 30-31.
# -------------------------------------------------------------------------

p4_age_columns <- function() {
  lower <- seq(15, 80, by = 5)
  data.frame(
    col   = sprintf("col%02d", 4:31),
    sex   = rep(c("men", "women"), times = length(lower)),
    age_lower = rep(lower, each = 2),
    stringsAsFactors = FALSE
  )
}


# -------------------------------------------------------------------------
# make_p4_region_cascade()
# Sums establishment rows (after select_cut and harmonise_comuna) to region
# x year x sex x five-year band (2014 onwards) and to region x year totals.
# Returns a list:
#   bands   region x year x sex x age_lower: in_care, controlled (< 7%)
#   totals  region x year: in_care_all_ages, controlled_lt7_all_ages,
#           controlled_lt8_80plus, controlled_programme_all_ages
# -------------------------------------------------------------------------

make_p4_region_cascade <- function(est) {
  cd <- rem_p4_codes
  est <- est[est$code %in% cd[c("registrations", "hba1c_below_7", "hba1c_below_8")], ]
  est$measure <- names(cd)[match(est$code, cd)]

  tot <- stats::aggregate(col01 ~ year + id_region + region + measure, data = est, FUN = sum)
  tot <- stats::reshape(tot, idvar = c("year", "id_region", "region"), timevar = "measure", direction = "wide")
  names(tot) <- sub("^col01\\.", "", names(tot))
  for (m in c("registrations", "hba1c_below_7", "hba1c_below_8")) if (!m %in% names(tot)) tot[[m]] <- NA_real_
  tot$hba1c_below_8[is.na(tot$hba1c_below_8) & tot$year >= 2017] <- 0
  totals <- data.frame(
    year = tot$year, id_region = tot$id_region, region = tot$region,
    in_care_all_ages = tot$registrations,
    controlled_lt7_all_ages = tot$hba1c_below_7,
    controlled_lt8_80plus = ifelse(tot$year >= 2017, tot$hba1c_below_8, NA_real_),
    # programme target: < 7% at all ages before 2017; < 7% under 80 plus
    # < 8% at 80+ from 2017
    controlled_programme_all_ages = ifelse(tot$year >= 2017, tot$hba1c_below_7 + tot$hba1c_below_8, tot$hba1c_below_7),
    stringsAsFactors = FALSE
  )

  ac <- p4_age_columns()
  ac <- ac[ac$age_lower < 80, ]
  b <- est[est$year >= first_year_age_bands & est$measure %in% c("registrations", "hba1c_below_7"), ]
  long <- do.call(rbind, lapply(seq_len(nrow(ac)), function(i) {
    data.frame(year = b$year, id_region = b$id_region, region = b$region, measure = b$measure,
               sex = ac$sex[i], age_lower = ac$age_lower[i], n = b[[ac$col[i]]], stringsAsFactors = FALSE)
  }))
  bands <- stats::aggregate(n ~ year + id_region + region + measure + sex + age_lower, data = long, FUN = sum)
  bands <- stats::reshape(bands, idvar = c("year", "id_region", "region", "sex", "age_lower"),
                          timevar = "measure", direction = "wide")
  names(bands) <- sub("^n\\.", "", names(bands))
  bands <- data.frame(bands[c("year", "id_region", "region", "sex", "age_lower")],
                      in_care = bands$registrations, controlled = bands$hba1c_below_7)
  bands$controlled[is.na(bands$controlled)] <- 0

  list(
    bands  = bands[order(bands$year, bands$id_region, bands$sex, bands$age_lower), ],
    totals = totals[order(totals$year, totals$id_region), ]
  )
}


# -------------------------------------------------------------------------
# Prevalence
# Two ENS waves: 2009-10 (fieldwork Oct 2009 - Sep 2010) and 2016-17
# (Aug 2016 - Mar 2017), placed at 2010 and 2017 for interpolation.
# Age groups 15-24, 25-44, 45-64, 65-79: they nest the REM and INE
# five-year bands, and finer ENS cells are too small.
# -------------------------------------------------------------------------

ens_age_groups <- c(15, 25, 45, 65, 80)

# read_ens_published(): official age-group figures, both sexes pooled
# (ENS 2016-17 first results, MINSAL Nov 2017, with ENS 2009-10 recomputed
# by MINSAL with the same definition). The official 12.3% (ages 15+) is
# reproduced within 0.4 points by fpg_or_dx in the microdata (11.9%, 12.7%
# counting diagnosis only in pregnancy). Stored as definition "official".
read_ens_published <- function(path) {
  x <- utils::read.csv(path, stringsAsFactors = FALSE, comment.char = "#")
  need <- c("wave_year", "age_lower", "age_upper", "sex", "definition", "prevalence", "source")
  miss <- setdiff(need, names(x))
  if (length(miss)) stop(path, ": missing columns ", paste(miss, collapse = ", "), call. = FALSE)
  x
}

# read_ens_2017(): ENS 2016-17 microdata (.sav), variables named as in the
# MINSAL codebook (Libro de Codigos F1/F2) and database manual:
#   Edad, Sexo (1 men, 2 women); Glucosa (fasting plasma glucose, mg/dl);
#   aux_Hemoglobina_A1C (numeric HbA1c %, ">14.7" stored as 14.7; measured
#   in people with self-reported diagnosis or capillary glucose >= 100);
#   di3 (ever told diabetes by a health professional; 1 yes); di4 (women:
#   only during pregnancy; 1 yes); di7_1 (treatment: medicines, 1);
#   di7_2 (insulin, 2); di7_3 (treatment without medicines, 3); as5_1 (health insurance, household roster line 1,
#   read as the respondent: 1-5 FONASA, 6 armed forces, 7 ISAPRE, 8 none,
#   9 other); design Conglomerado, Estrato.
# Weight: Fexp_F1F2EX1p_Corr, the manual's weight for questionnaire F1
# crossed with laboratory exam Ex1 (Glucosa, Hemoglobina_A1C).
# Fasting hours before the blood draw: the variable is taken from
# ENS_FASTING_VAR when set, otherwise the one column whose name or label
# mentions fasting ("ayun"). With none or several, fasting is NA (the
# fasting sensitivity is then skipped) and the candidates are kept in
# attr(, "fasting_candidates").
find_ens_fasting_var <- function(path, var = Sys.getenv("ENS_FASTING_VAR")) {
  meta <- haven::read_sav(path, n_max = 0)
  lab <- vapply(meta, function(x) { l <- attr(x, "label"); if (is.null(l)) "" else as.character(l) }, "")
  cand <- names(meta)[grepl("ayun", names(meta), ignore.case = TRUE) | grepl("ayun", lab, ignore.case = TRUE)]
  cands <- data.frame(variable = cand, label = lab[cand], stringsAsFactors = FALSE)
  # Horas_ayuno (hours of fasting) is the variable the official DMTayuno uses
  # (glucose counted only with >= 8 h fasting); ENS_FASTING_VAR overrides it.
  chosen <- if (nzchar(var)) var else if ("Horas_ayuno" %in% cand) "Horas_ayuno" else
    if (length(cand) == 1) cand else NA_character_
  if (!is.na(chosen) && !chosen %in% names(meta)) stop("ENS_FASTING_VAR '", chosen, "' is not in the file", call. = FALSE)
  list(variable = chosen, candidates = cands)
}

read_ens_2017 <- function(path) {
  vars <- c("Edad", "Sexo", "Glucosa", "aux_Hemoglobina_A1C", "di3", "di4", "di7_1", "di7_2", "di7_3",
            "as5_1", "Region", "Conglomerado", "Estrato", "Fexp_F1F2EX1p_Corr")
  fv <- find_ens_fasting_var(path)
  if (!is.na(fv$variable)) vars <- c(vars, fv$variable)
  d <- haven::read_sav(path, col_select = dplyr::all_of(vars))
  d <- as.data.frame(lapply(d, function(x) as.numeric(haven::zap_labels(x))))
  dx <- d$di3 %in% 1 & !(d$di4 %in% 1)
  data.frame(
    age = d$Edad, sex = ifelse(d$Sexo == 1, "men", "women"),
    fpg = d$Glucosa, hba1c = d$aux_Hemoglobina_A1C,
    dx = dx,
    medicated = dx & (d$di7_1 %in% 1 | d$di7_2 %in% 2),
    treated_any = dx & (d$di7_1 %in% 1 | d$di7_2 %in% 2 | d$di7_3 %in% 3),
    insurance = ifelse(d$as5_1 %in% 1:5, "FONASA", ifelse(d$as5_1 %in% 7, "ISAPRE", "Other or none")),
    ens_region = d$Region,
    weight = d$Fexp_F1F2EX1p_Corr, strata = d$Estrato, psu = d$Conglomerado,
    fasting_hours = if (is.na(fv$variable)) NA_real_ else d[[fv$variable]],
    stringsAsFactors = FALSE
  ) |> structure(fasting_variable = fv$variable, fasting_candidates = fv$candidates)
}

# Analysis sample: lab weight present, ages 15-79; a person without a
# glucose value counts for fpg_or_dx only if diagnosed (else NA, dropped).
# Definition: fpg_or_dx (glucose >= 126 or diagnosis outside pregnancy).
ens_design <- function(ens, age_min = 15, age_max = 79) {
  d <- ens[!is.na(ens$weight) & ens$weight > 0 & ens$age >= age_min & ens$age <= age_max, ]
  d$fpg_or_dx <- ifelse(d$dx, 1, as.numeric(d$fpg >= 126))                # NA only if no glucose and no diagnosis
  # Sensitivity: glucose counts only after >= 8 h fasting (the ENS 2009-10
  # rule); a non-diagnosed person without a valid fasting glucose is NA.
  d$fpg_or_dx_fast8 <- ifelse(d$dx, 1, ifelse(!is.na(d$fasting_hours) & d$fasting_hours >= 8,
                                               as.numeric(d$fpg >= 126), NA_real_))
  d$age_lower <- ens_age_groups[findInterval(d$age, ens_age_groups)]
  options(survey.lonely.psu = "adjust")
  survey::svydesign(ids = ~psu, strata = ~strata, weights = ~weight, data = d, nest = TRUE)
}

estimate_ens_prevalence <- function(ens, wave_year) {
  des <- ens_design(ens)
  d <- des$variables
  defs <- c("fpg_or_dx", if (any(!is.na(d$fasting_hours))) "fpg_or_dx_fast8")
  out <- lapply(defs, function(def) {
    e <- survey::svyby(stats::as.formula(paste0("~", def)), ~sex + age_lower, des, survey::svymean, na.rm = TRUE)
    n <- stats::aggregate(stats::as.formula(paste(def, "~ sex + age_lower")), data = d[!is.na(d[[def]]), ], FUN = length)
    data.frame(wave_year = wave_year, sex = e$sex, age_lower = e$age_lower,
               age_upper = ens_age_groups[match(e$age_lower, ens_age_groups) + 1] - 1, definition = def,
               prevalence = e[[def]], se = e$se,
               n = n[[def]][match(paste(e$sex, e$age_lower), paste(n$sex, n$age_lower))],
               source = paste("ENS", wave_year, "microdata"), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out)
  # crude 15-79 totals, to check against the official figure
  attr(out, "crude") <- sapply(defs, function(def) {
    m <- survey::svymean(stats::as.formula(paste0("~", def)), des, na.rm = TRUE)
    c(prevalence = unname(stats::coef(m)), se = unname(survey::SE(m)))
  })
  out
}

# estimate_ens_cascade(): among people with diabetes (fpg_or_dx), ages
# 15-79, overall and by insurance: aware (diagnosis), medicated, HbA1c
# measured, and glycaemic control at two thresholds, HbA1c < 7% (the REM
# programme indicator) and < 8% (the WHO 2030 coverage target), each among
# all with diabetes (unmeasured counted as not controlled), among the
# diagnosed (the denominator of the WHO target) and among the measured.
# "Controlled / all with diabetes" is a biological state, not a care
# outcome: it includes undiagnosed people with low HbA1c
# (controlled_undiagnosed). controlled_treated (any treatment and HbA1c
# below the threshold) is the survey quantity closest to E. Suffix "_8"
# marks the < 8% threshold.
estimate_ens_cascade <- function(ens) {
  des <- ens_design(ens)
  des <- subset(des, !is.na(fpg_or_dx) & fpg_or_dx == 1)
  des <- stats::update(des,
                       hba1c_measured = as.numeric(!is.na(hba1c)),
                       controlled = as.numeric(!is.na(hba1c) & hba1c < 7),
                       controlled_8 = as.numeric(!is.na(hba1c) & hba1c < 8),
                       aware = as.numeric(dx), medicated_n = as.numeric(medicated),
                       treated_any_n = as.numeric(treated_any))
  des <- stats::update(des,
                       controlled_undiagnosed = as.numeric(controlled == 1 & aware == 0),
                       controlled_treated = as.numeric(controlled == 1 & treated_any_n == 1),
                       controlled_undiagnosed_8 = as.numeric(controlled_8 == 1 & aware == 0),
                       controlled_treated_8 = as.numeric(controlled_8 == 1 & treated_any_n == 1))
  f <- ~aware + medicated_n + treated_any_n + hba1c_measured + controlled +
    controlled_undiagnosed + controlled_treated + controlled_8 + controlled_undiagnosed_8 + controlled_treated_8
  one <- function(des, group) {
    e <- survey::svymean(f, des)
    m <- survey::svymean(~controlled + controlled_8, subset(des, hba1c_measured == 1))
    a <- survey::svymean(~controlled + controlled_8, subset(des, aware == 1))
    data.frame(group = group, n = nrow(des$variables),
               indicator = c("aware", "medicated", "treated_any", "hba1c_measured", "controlled_all",
                             "controlled_undiagnosed", "controlled_treated", "controlled_all_8",
                             "controlled_undiagnosed_8", "controlled_treated_8",
                             "controlled_among_measured", "controlled_among_measured_8",
                             "controlled_among_diagnosed", "controlled_among_diagnosed_8"),
               estimate = c(unname(stats::coef(e)), unname(stats::coef(m)), unname(stats::coef(a))),
               se = c(unname(survey::SE(e)), unname(survey::SE(m)), unname(survey::SE(a))),
               stringsAsFactors = FALSE)
  }
  out <- one(des, "All")
  for (g in c("FONASA", "ISAPRE")) out <- rbind(out, one(subset(des, insurance == g), g))
  out$lower <- pmax(out$estimate - 1.96 * out$se, 0)
  out$upper <- pmin(out$estimate + 1.96 * out$se, 1)
  out
}

# estimate_ens_national_ec(): national effective coverage of diabetes care
# from ENS 2016-17 (ages 15-79, all insurances, public and private care),
# requested by Rolando 2026-12-20. In the whole 15-79 population (not only
# people with diabetes) it estimates the prevalence of
#   ec_treated : diabetes (fpg_or_dx) AND any treatment AND HbA1c < 7%
#   ec_any     : diabetes AND HbA1c < 7% (includes undiagnosed/untreated)
#   diabetes   : fpg_or_dx
# and the ratios ec / diabetes (national effective coverage; ratio
# estimates with survey SEs). Overall and by insurance (FONASA, ISAPRE).
# The public contribution divides the REM controlled count of 2017 (public
# PSCV, 15-79) by ec_treated x INE population 15-79 of 2017; its interval
# comes from the survey interval of ec_treated only (REM is a complete count).
estimate_ens_national_ec <- function(ens, rem_2017 = NULL) {
  des <- ens_design(ens)
  des <- subset(des, !is.na(fpg_or_dx))
  des <- stats::update(des,
    diabetes = fpg_or_dx,
    ec_treated = as.numeric(fpg_or_dx == 1 & treated_any & !is.na(hba1c) & hba1c < 7),
    ec_any = as.numeric(fpg_or_dx == 1 & !is.na(hba1c) & hba1c < 7))
  one <- function(d, group) {
    m <- survey::svymean(~ec_treated + ec_any + diabetes, d)
    r <- survey::svyratio(~ec_treated + ec_any, ~diabetes, d)
    rbind(
      data.frame(group = group, quantity = c("prev_ec_treated", "prev_ec_any", "prev_diabetes"),
                 estimate = unname(stats::coef(m)), se = unname(survey::SE(m))),
      data.frame(group = group, quantity = c("national_ec_treated", "national_ec_any"),
                 estimate = unname(stats::coef(r)), se = unname(survey::SE(r))))
  }
  out <- one(des, "All")
  for (g in c("FONASA", "ISAPRE")) out <- rbind(out, one(subset(des, insurance == g), g))
  out$lower <- pmax(out$estimate - 1.96 * out$se, 0)
  out$upper <- out$estimate + 1.96 * out$se
  if (!is.null(rem_2017)) {
    pe <- out[out$group == "All" & out$quantity == "prev_ec_treated", ]
    national_controlled <- pe$estimate * rem_2017$population
    out <- rbind(out, data.frame(
      group = "All", quantity = c("national_controlled_treated_n", "public_controlled_n", "public_share_of_national_ec"),
      estimate = c(national_controlled, rem_2017$controlled, rem_2017$controlled / national_controlled),
      se = NA_real_,
      lower = c(pe$lower * rem_2017$population, rem_2017$controlled, rem_2017$controlled / (pe$upper * rem_2017$population)),
      upper = c(pe$upper * rem_2017$population, rem_2017$controlled, rem_2017$controlled / (pe$lower * rem_2017$population))))
  }
  out
}

# read_ens_2010(): ENS 2009-10 microdata (.sav, MINSAL SPSS release of July
# 2012), returned with the columns of read_ens_2017() so that both surveys
# use the same case definition and estimators. Variables as in the MINSAL
# database manual: EDAD, SEXO (1 men, 2 women); GLUBASAL (fasting plasma
# glucose, mg/dl); HBGLICOA1C (HbA1c %, measured by HPLC in people with a
# self-reported diagnosis or capillary glucose >= 100); di3, di4 as in
# 2016-17; di7_1 medicines, di7_2 insulin, di7_3 treatment without medicines
# (each 1 yes, 2 no); ns5 (insurance: 1-5 public, 6 armed forces, 7 ISAPRE,
# 8 none, 9 unknown, 10 other); ayuno (hours since the last meal, stored as
# a time); design estrato, conglomerado1. Weight: FEXP_ex, the revised
# laboratory weight (the manual's choice for questionnaire F1 with exams).
read_ens_2010 <- function(path) {
  vars <- c("EDAD", "SEXO", "GLUBASAL", "HBGLICOA1C", "di3", "di4", "di7_1", "di7_2", "di7_3",
            "ns5", "ayuno", "estrato", "conglomerado1", "FEXP_ex")
  d <- haven::read_sav(path, col_select = dplyr::all_of(vars))
  d <- as.data.frame(lapply(d, function(x) as.numeric(haven::zap_labels(x))))
  dx <- d$di3 %in% 1 & !(d$di4 %in% 1)
  data.frame(
    age = d$EDAD, sex = ifelse(d$SEXO == 1, "men", "women"),
    fpg = d$GLUBASAL, hba1c = d$HBGLICOA1C,
    dx = dx,
    medicated = dx & (d$di7_1 %in% 1 | d$di7_2 %in% 1),
    treated_any = dx & (d$di7_1 %in% 1 | d$di7_2 %in% 1 | d$di7_3 %in% 1),
    insurance = ifelse(d$ns5 %in% 1:5, "FONASA", ifelse(d$ns5 %in% 7, "ISAPRE", "Other or none")),
    weight = d$FEXP_ex, strata = d$estrato, psu = d$conglomerado1,
    fasting_hours = d$ayuno / 3600,
    stringsAsFactors = FALSE
  )
}

# estimate_hba1c_shift(): is HbA1c measured on the same scale in the two
# surveys? Mean difference (2009-10 minus 2016-17) among people without a
# diagnosis and with fasting glucose of 90 to 125 mg/dl, ages 15-79, from a
# linear model adjusted for glucose, age and sex (unweighted: a comparison
# of measurements, not a population estimate). Treatment cannot explain a
# difference in this group. 95% CI from the model.
estimate_hba1c_shift <- function(ens2010, ens2017) {
  one <- function(ens, survey) {
    d <- ens_design(ens)$variables
    d <- d[!d$dx & !is.na(d$hba1c) & !is.na(d$fpg) & d$fpg >= 90 & d$fpg < 126, ]
    data.frame(hba1c = d$hba1c, fpg = d$fpg, age = d$age, sex = d$sex, early = survey == 2010)
  }
  x <- rbind(one(ens2010, 2010), one(ens2017, 2017))
  fit <- stats::lm(hba1c ~ fpg + age + sex + early, data = x)
  ci <- stats::confint(fit)["earlyTRUE", ]
  data.frame(estimate = stats::coef(fit)[["earlyTRUE"]], lower = ci[[1]], upper = ci[[2]],
             n_2010 = sum(x$early), n_2017 = sum(!x$early))
}

# ens_ci_factors(): 95% CI bounds of the crude prevalence at ages 15-79 in
# each survey, relative to its estimate, for the ci_low/ci_high scenarios.
# prev2010, prev2017: estimate_ens_prevalence().
ens_ci_factors <- function(prev2010, prev2017, definition = "fpg_or_dx") {
  rel <- vapply(list(prev2010, prev2017), function(p) {
    cr <- attr(p, "crude")[, definition]
    1.96 * cr[["se"]] / cr[["prevalence"]]
  }, numeric(1))
  data.frame(wave_year = c(2010, 2017), low = 1 - rel, high = 1 + rel)
}


# -------------------------------------------------------------------------
# interpolate_prevalence()
# Prevalence for every year in `years`, per sex x age group. Scenarios:
#   linear     linear between 2010 and 2017, constant outside   [primary]
#   flat2017   2017 value for every year
#   flat2010   2010 value for every year
#   extrap     linear between 2010 and 2017, extrapolated after 2017
#              with the same slope (bounded to [0, 1])
#   ci_low / ci_high  linear, with every cell of a wave scaled by the ratio
#              of that wave's crude 95% CI bound to its crude estimate
#              (`ci_factors`: wave_year, low, high). Scaling the crude CI,
#              not putting each cell at its own bound, avoids treating the
#              cells as perfectly correlated.
# With no 2010 row for a definition, only flat2017 is returned.
# -------------------------------------------------------------------------

interpolate_prevalence <- function(prev, years, definition, ci_factors = NULL, w1 = 2010, w2 = 2017) {
  p <- prev[prev$definition == definition, ]
  if (!nrow(p)) stop("No prevalence rows for definition ", definition, call. = FALSE)
  if (any(p$sex == "both")) {
    both <- p[p$sex == "both", ]
    p <- rbind(p[p$sex != "both", ], transform(both, sex = "men"), transform(both, sex = "women"))
  }
  if (!"se" %in% names(p)) p$se <- NA_real_
  key <- unique(p[c("sex", "age_lower", "age_upper")])
  if (!any(p$wave_year == w1)) {
    return(do.call(rbind, lapply(seq_len(nrow(key)), function(i) {
      data.frame(year = years, sex = key$sex[i], age_lower = key$age_lower[i], age_upper = key$age_upper[i],
                 scenario = "flat2017", definition = definition,
                 prevalence = p$prevalence[p$sex == key$sex[i] & p$age_lower == key$age_lower[i] & p$wave_year == w2],
                 stringsAsFactors = FALSE)
    })))
  }
  scen <- c("linear", "flat2017", "flat2010", "extrap", if (!is.null(ci_factors)) c("ci_low", "ci_high"))
  out <- list()
  for (i in seq_len(nrow(key))) {
    k <- p[p$sex == key$sex[i] & p$age_lower == key$age_lower[i], ]
    a <- k$prevalence[k$wave_year == w1]; b <- k$prevalence[k$wave_year == w2]
    if (length(a) != 1 || length(b) != 1) stop("Need one value per wave for ", key$sex[i], " ", key$age_lower[i], call. = FALSE)
    for (s in scen) {
      va <- a; vb <- b
      if (s %in% c("ci_low", "ci_high")) {
        col <- if (s == "ci_low") "low" else "high"
        va <- a * ci_factors[[col]][ci_factors$wave_year == w1]
        vb <- b * ci_factors[[col]][ci_factors$wave_year == w2]
      }
      t <- (years - w1) / (w2 - w1)
      v <- switch(s,
        linear = , ci_low = , ci_high = va + (vb - va) * pmin(pmax(t, 0), 1),
        flat2017 = rep(b, length(years)),
        flat2010 = rep(a, length(years)),
        extrap   = a + (b - a) * pmax(t, 0)
      )
      out[[length(out) + 1]] <- data.frame(year = years, sex = key$sex[i], age_lower = key$age_lower[i],
                                           age_upper = key$age_upper[i], scenario = s, definition = definition,
                                           prevalence = pmin(pmax(v, 0), 1), stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, out)
}


# -------------------------------------------------------------------------
# Population
# read_ine_population(): INE estimates and projections base 2017, by comuna,
# sex, urban/rural and five-year age group, 2002-2035 (columns Comuna,
# "Sexo (1=Hombre 2=Mujer)", "Grupo edad", "Poblacion <year>"). Comunas are
# mapped to 2018 regions with DPA2018. Returns region x year x sex x
# age_lower (start of the five-year group; 80 = 80+).
# read_ine_national_2024(): INE base 2024 (post-census 2024), national, by
# single age and sex, population at 30 June; regrouped to five-year bands.
# -------------------------------------------------------------------------

ine_age_lower <- function(label) {
  x <- tolower(stringi::stri_trans_general(label, "Latin-ASCII"))
  as.integer(ifelse(grepl("^0 ano", x), "0", sub("^(de )?([0-9]+).*$", "\\2", x)))
}

read_ine_population <- function(path, dpa_data, years, sheet = 1) {
  x <- as.data.frame(readxl::read_excel(path, sheet = sheet))
  nm <- names(x)
  plain <- tolower(stringi::stri_trans_general(nm, "Latin-ASCII"))
  pop_cols <- nm[grepl("^poblacion ?[0-9]{4}$", plain)]
  sex_col  <- nm[grepl("^sexo", plain)][1]
  age_col  <- nm[grepl("^grupo edad$|^edad$", plain)][1]
  com_col  <- nm[plain == "comuna"][1]
  if (!length(pop_cols) || anyNA(c(sex_col, age_col, com_col))) {
    stop(basename(path), ": expected columns Comuna, Sexo, Grupo edad, Poblacion <year>; found ",
         paste(nm, collapse = ", "), call. = FALSE)
  }
  pop_years <- as.integer(sub(".*([0-9]{4})$", "\\1", plain[match(pop_cols, nm)]))
  if (!all(years %in% pop_years)) stop("Population years missing: ", paste(setdiff(years, pop_years), collapse = ", "), call. = FALSE)
  code <- sprintf("%05d", as.integer(x[[com_col]]))
  map <- unique(rbind(
    data.frame(code = sprintf("%05d", as.integer(dpa_data$id_comuna)), id_region = dpa_data$id_region2, region = dpa_data$region2),
    data.frame(code = sprintf("%05d", as.integer(dpa_data$id_comuna2)), id_region = dpa_data$id_region2, region = dpa_data$region2)
  ))
  map <- map[!duplicated(map$code), ]
  if (any(!code %in% map$code)) stop("Comuna codes not in DPA2018: ", paste(unique(code[!code %in% map$code]), collapse = ", "), call. = FALSE)
  sex <- ifelse(as.integer(x[[sex_col]]) == 1L, "men", "women")
  age <- ine_age_lower(x[[age_col]])
  if (anyNA(age)) stop("Unreadable age groups: ", paste(unique(x[[age_col]][is.na(age)]), collapse = ", "), call. = FALSE)
  long <- do.call(rbind, lapply(which(pop_years %in% years), function(j) {
    data.frame(year = pop_years[j], id_region = map$id_region[match(code, map$code)],
               region = map$region[match(code, map$code)], sex = sex,
               age = age, population = as.numeric(x[[pop_cols[j]]]), stringsAsFactors = FALSE)
  }))
  stats::aggregate(population ~ year + id_region + region + sex + age, data = long, FUN = sum)
}

read_ine_national_2024 <- function(path, years) {
  x <- as.data.frame(readxl::read_excel(path))
  names(x) <- toupper(names(x))
  d <- as.Date(x$FECHA, format = "%d/%m/%Y")
  x <- x[!is.na(d) & format(d, "%d/%m") == "30/06" & as.integer(format(d, "%Y")) %in% years, ]
  if (!nrow(x)) stop(basename(path), ": no 30 June rows for the requested years", call. = FALSE)
  out <- data.frame(year = as.integer(substr(x$FECHA, nchar(x$FECHA) - 3, nchar(x$FECHA))),
                    id_region = "00", region = "Chile",
                    sex = ifelse(x$SEXO == "H", "men", "women"),
                    age = pmin(as.integer(x$EDAD) %/% 5 * 5, 80), population = as.numeric(x$POBLACION))
  out$age[as.integer(x$EDAD) < 5] <- ifelse(as.integer(x$EDAD[as.integer(x$EDAD) < 5]) == 0, 0L, 1L)
  stats::aggregate(population ~ year + id_region + region + sex + age, data = out, FUN = sum)
}

# Optional public-sector denominator: population x FONASA share of the
# region, sex and age group. `fonasa` must have year, id_region, sex,
# age_lower, age_upper and beneficiaries (FONASA open data, by hand).
apply_fonasa_share <- function(pop, fonasa) {
  pop$age_lower_f <- NA_real_
  g <- unique(fonasa[c("age_lower", "age_upper")])
  for (i in seq_len(nrow(g))) pop$age_lower_f[pop$age >= g$age_lower[i] & pop$age <= g$age_upper[i]] <- g$age_lower[i]
  grp <- stats::aggregate(population ~ year + id_region + sex + age_lower_f, data = pop, FUN = sum)
  names(grp)[names(grp) == "population"] <- "pop_group"
  f <- merge(grp, fonasa, by.x = c("year", "id_region", "sex", "age_lower_f"), by.y = c("year", "id_region", "sex", "age_lower"))
  f$share <- pmin(f$beneficiaries / f$pop_group, 1)
  out <- merge(pop, f[c("year", "id_region", "sex", "age_lower_f", "share")], all.x = TRUE)
  if (anyNA(out$share)) stop("FONASA share missing for some region x year x sex x age cells", call. = FALSE)
  out$population <- out$population * out$share
  out[c("year", "id_region", "region", "sex", "age", "population")]
}


# -------------------------------------------------------------------------
# make_effective_coverage()
# need = sum over sex x age group of prevalence x population (ages 15-79;
# `age` in `population` is a single year or the start of a five-year band).
# Joins the REM numerators (ages 15-79, 2014 onwards). Returns region and
# national rows per year x scenario (national only when the population is
# national) with:
#   need, in_care, controlled,
#   care_coverage      in_care / need
#   effective_coverage controlled / need
#   control_in_care    controlled / in_care (programme glycaemic control Q,
#                      ages 15-79; the chapter 1 indicator)
#   in_care_exceeds_need flag (in_care > need: denominator too small)
# -------------------------------------------------------------------------

make_effective_coverage <- function(cascade, prevalence_years, population, population_label) {
  pop <- population[population$age >= 15 & population$age <= 79, ]
  groups <- unique(prevalence_years[c("sex", "age_lower", "age_upper")])
  pop$age_lower_p <- NA_real_
  for (i in seq_len(nrow(groups))) {
    pop$age_lower_p[pop$sex == groups$sex[i] & pop$age >= groups$age_lower[i] & pop$age <= groups$age_upper[i]] <- groups$age_lower[i]
  }
  if (anyNA(pop$age_lower_p)) stop("Prevalence groups do not cover ages 15-79 for both sexes", call. = FALSE)
  pg <- stats::aggregate(population ~ year + id_region + region + sex + age_lower_p, data = pop, FUN = sum)
  m <- merge(pg, prevalence_years, by.x = c("year", "sex", "age_lower_p"), by.y = c("year", "sex", "age_lower"))
  m$need <- m$population * m$prevalence
  need <- stats::aggregate(cbind(need, population) ~ year + id_region + region + scenario + definition, data = m, FUN = sum)

  num <- stats::aggregate(cbind(in_care, controlled) ~ year + id_region, data = cascade$bands, FUN = sum)
  national_only <- all(need$id_region == "00")
  if (national_only) {
    num <- stats::aggregate(cbind(in_care, controlled) ~ year, data = num, FUN = sum)
    out <- merge(need, num, by = "year")
  } else {
    reg <- merge(need, num, by = c("year", "id_region"))
    nat <- stats::aggregate(cbind(need, population, in_care, controlled) ~ year + scenario + definition, data = reg, FUN = sum)
    nat$id_region <- "00"; nat$region <- "Chile"
    out <- rbind(reg[names(nat)], nat)
  }
  out$population_source  <- population_label
  out$care_coverage      <- out$in_care / out$need
  out$effective_coverage <- out$controlled / out$need
  out$control_in_care    <- out$controlled / out$in_care
  out$in_care_exceeds_need <- out$in_care > out$need
  out[order(out$definition, out$scenario, out$id_region, out$year), ]
}

# -------------------------------------------------------------------------
# Joint uncertainty of national effective coverage and its two parts
# (requested by Rolando 2026-12-21).
# The public contribution E_t = controlled_t / need_t and the part outside
# the programme, (people treated and controlled - public count) / need_2017,
# share the ENS 2016-17 prevalence through need. Earlier intervals varied
# them separately and combined them as independent errors. Here every
# replicate of the ENS sample gives, from the same draw, the sex x age
# prevalence (hence need in every year), the prevalence of people treated
# and controlled and the national ratio, so all quantities move together.
# Replicates: Rao-Wu rescaling bootstrap of PSUs within strata (n_h - 1
# PSUs drawn with replacement, weights rescaled by n_h / (n_h - 1)); a
# stratum with one PSU keeps its weights (no variance contribution, as
# survey.lonely.psu = "certainty"). The ENS 2009-10 is an independent sample
# resampled in the same way with its own seed; in the primary scenario its
# prevalence affects only the years before 2017, through the interpolation.
# National effective coverage in 2009-10 comes from the same replicates, as
# measured and with HbA1c lowered by the between-survey difference
# (hba1c_shift: estimate_hba1c_shift(), held fixed).
# Intervals: 2.5th and 97.5th percentiles of the replicates; alpha 0.05.
# The point estimates are the full-sample values and equal the primary ones
# (checked).
# -------------------------------------------------------------------------

rao_wu_multipliers <- function(strata, psu, reps, seed) {
  set.seed(seed)
  id <- paste(strata, psu, sep = "\r")
  u <- unique(data.frame(strata = strata, id = id, stringsAsFactors = FALSE))
  u <- u[order(u$strata, u$id), ]
  m <- matrix(1, nrow(u), reps)
  for (h in unique(u$strata)) {
    i <- which(u$strata == h); n <- length(i)
    if (n < 2) next
    m[i, ] <- vapply(seq_len(reps), function(r) tabulate(sample.int(n, n - 1, replace = TRUE), n) * n / (n - 1),
                     numeric(n))
  }
  m[match(id, u$id), , drop = FALSE]
}

# ens: read_ens_2017(); ens2010: read_ens_2010(); population:
# read_ine_population() (region x year x sex x age); ec_national: rows of
# make_effective_coverage() for Chile (id_region "00"), primary scenario
# (linear, fpg_or_dx, INE base 2017), one per year.
bootstrap_national_ec <- function(ens, ens2010, population, ec_national, hba1c_shift, reps = 1000, seed = 20261221,
                                  year_ref = 2017, w1 = 2010, w2 = 2017) {
  d <- ens_design(ens)$variables
  d <- d[!is.na(d$fpg_or_dx), ]
  d$ec_treated <- as.numeric(d$fpg_or_dx == 1 & d$treated_any & !is.na(d$hba1c) & d$hba1c < 7)
  d$cell <- paste(d$sex, d$age_lower)
  cells <- sort(unique(d$cell))
  W <- d$weight * cbind(1, rao_wu_multipliers(d$strata, d$psu, reps, seed))
  sw <- function(x) colSums(x * W)
  prev_cell <- t(vapply(cells, function(k) { i <- d$cell == k; colSums(d$fpg_or_dx[i] * W[i, , drop = FALSE]) / colSums(W[i, , drop = FALSE]) },
                        numeric(ncol(W))))                         # cells x (1 + reps)
  prev_ec <- sw(d$ec_treated) / colSums(W)
  prev_ec_non_fonasa <- sw(d$ec_treated * (d$insurance != "FONASA")) / colSums(W)
  ec_ratio <- sw(d$ec_treated) / sw(d$fpg_or_dx)
  ec_ratio_ins <- function(g) { i <- d$insurance == g; sw(d$ec_treated * i) / sw(d$fpg_or_dx * i) }   # by insurer
  dx_ratio <- sw(d$fpg_or_dx * d$dx) / sw(d$fpg_or_dx)              # diagnosed among people with diabetes
  tr_ratio <- sw(d$fpg_or_dx * d$treated_any) / sw(d$fpg_or_dx)     # any treatment among people with diabetes

  # ENS 2009-10: independent sample, own replicates
  e <- ens_design(ens2010)$variables
  e <- e[!is.na(e$fpg_or_dx), ]
  e$cell <- paste(e$sex, e$age_lower)
  if (!setequal(e$cell, cells)) stop("Sex x age cells differ between the two surveys", call. = FALSE)
  W10 <- e$weight * cbind(1, rao_wu_multipliers(e$strata, e$psu, reps, seed + 1))
  p10 <- t(vapply(cells, function(k) { i <- e$cell == k; colSums(e$fpg_or_dx[i] * W10[i, , drop = FALSE]) / colSums(W10[i, , drop = FALSE]) },
                  numeric(ncol(W10))))
  ec_ratio_2010 <- function(shift) {
    num <- as.numeric(e$fpg_or_dx == 1 & e$treated_any & !is.na(e$hba1c) & e$hba1c - shift < 7)
    colSums(num * W10) / colSums(e$fpg_or_dx * W10)
  }
  ec10 <- ec_ratio_2010(0); ec10_aligned <- ec_ratio_2010(hba1c_shift)

  # national population by year x prevalence cell, ages 15-79
  pop <- population[population$age >= 15 & population$age <= 79, ]
  pop$cell <- paste(pop$sex, ens_age_groups[findInterval(pop$age, ens_age_groups)])
  pop <- stats::aggregate(population ~ year + cell, data = pop, FUN = sum)
  years <- sort(unique(ec_national$year))
  need <- t(vapply(years, function(y) {
    tt <- min(max((y - w1) / (w2 - w1), 0), 1)
    pr <- p10 + (prev_cell - p10) * tt
    pp <- pop$population[pop$year == y][match(cells, pop$cell[pop$year == y])]
    if (anyNA(pp)) stop("Population cells missing for ", y, call. = FALSE)
    colSums(pmin(pr, 1) * pp)
  }, numeric(ncol(W))))                                            # years x (1 + reps)
  ecn <- ec_national[match(years, ec_national$year), ]
  if (any(abs(need[, 1] / ecn$need - 1) > 1e-8)) stop("Full-sample need differs from the primary need", call. = FALSE)

  iref <- which(years == year_ref)
  pop_ref <- ecn$population[iref]; pub_ref <- ecn$controlled[iref]
  public <- ecn$controlled / need                                  # years x (1 + reps)
  treated_controlled_n <- prev_ec * pop_ref
  outside <- (treated_controlled_n - pub_ref) / need[iref, ]
  national <- sweep(public, 2, outside, "+")
  care <- ecn$in_care / need                                       # care coverage C, years x (1 + reps)
  since_first <- function(x) sweep(log(x), 2, log(x[1, ]))         # log change since the first year
  share <- pub_ref / treated_controlled_n
  # split of the outside part: people treated and controlled without FONASA
  # (ISAPRE, other or none), and FONASA beneficiaries treated and controlled
  # beyond the programme count (sums exactly to the outside part)
  outside_non_fonasa <- prev_ec_non_fonasa * pop_ref / need[iref, ]
  outside_fonasa <- outside - outside_non_fonasa

  summ <- function(quantity, year, x) {
    x <- matrix(x, ncol = ncol(W))
    q <- apply(x[, -1, drop = FALSE], 1, stats::quantile, probs = c(0.025, 0.975), names = FALSE)
    data.frame(quantity = quantity, year = year, estimate = x[, 1], lower = q[1, ], upper = q[2, ],
               se_boot = apply(x[, -1, drop = FALSE], 1, stats::sd), reps = reps,
               method = "joint replicate bootstrap", stringsAsFactors = FALSE)
  }
  out <- rbind(
    summ("national_ec_survey_ratio", year_ref, ec_ratio),
    summ("national_ec_survey_ratio", w1, ec10),
    summ("national_ec_survey_ratio_hba1c_aligned", w1, ec10_aligned),
    summ("national_ec_survey_difference", w1, ec_ratio - ec10),       # 2016-17 minus 2009-10
    summ("national_ec_survey_difference_hba1c_aligned", w1, ec_ratio - ec10_aligned),
    summ("national_ec_survey_ratio_fonasa", year_ref, ec_ratio_ins("FONASA")),
    summ("national_ec_survey_ratio_isapre", year_ref, ec_ratio_ins("ISAPRE")),
    summ("national_treated_controlled_n", year_ref, treated_controlled_n),
    summ("public_share_of_treated_controlled", year_ref, share),
    summ("outside_programme_points", year_ref, outside),
    summ("outside_non_fonasa_points", year_ref, outside_non_fonasa),
    summ("outside_fonasa_points", year_ref, outside_fonasa),
    # care cascade in people (reference year): survey shares x modelled need
    summ("diagnosed_n", year_ref, dx_ratio * need[iref, ]),
    summ("treated_n", year_ref, tr_ratio * need[iref, ]),
    summ("outside_programme_n", year_ref, treated_controlled_n - pub_ref),
    summ("need", years, need),
    summ("care_coverage", years, care),
    summ("public_contribution", years, public),
    # log changes since the first year (Table 2): both years share the draw
    summ("dlog_public_contribution", years, since_first(public)),
    summ("dlog_care_coverage", years, since_first(care)),
    summ("national_ec_modelled", years, national),
    summ("national_treated_controlled_n_modelled", years, national * need),
    summ("public_share_modelled", years, public / national),
    # cascade step proportions (each step over the previous one), for the arrows in Figure 1
    summ("step_diagnosed_of_need", year_ref, dx_ratio),
    summ("step_treated_of_diagnosed", year_ref, tr_ratio / dx_ratio),
    summ("treated_of_need", year_ref, tr_ratio),
    summ("step_controlled_of_treated", years, sweep(national, 2, tr_ratio, "/")),
    summ("outside_programme_n_modelled", years, sweep(need, 2, outside, "*")),
    # projected cascade: 2016-17 survey proportions applied to each year's need
    summ("diagnosed_n_projected", years, sweep(need, 2, dx_ratio, "*")),
    summ("treated_n_projected", years, sweep(need, 2, tr_ratio, "*")),
    # layers of need for the need / met need / unmet need figure (shares of need)
    summ("unmet_points", years, 1 - national),
    summ("enrolled_not_controlled_points", years, (ecn$in_care - ecn$controlled) / need),
    summ("not_enrolled_unmet_points", years, sweep(1 - ecn$in_care / need, 2, outside, "-")))
  # correlation of the two parts in the reference year (what the earlier
  # independent combination ignored)
  attr(out, "cor_public_outside_ref") <- stats::cor(public[iref, -1], outside[-1])
  out
}

# estimate_ens_non_public_direct(): sensitivity analysis for the part of
# national effective coverage outside the public programme, estimated
# directly in the ENS 2016-17 as people with diabetes who are treated and
# controlled (HbA1c < 7%) and are not FONASA beneficiaries (ISAPRE, other
# or none), over all people with diabetes, 15-79; also ISAPRE only and
# FONASA (for comparison with the public contribution). Ratio estimates
# with linearised survey SEs, 95% CI, as the other ENS estimates.
estimate_ens_non_public_direct <- function(ens) {
  des <- subset(ens_design(ens), !is.na(fpg_or_dx))
  des <- stats::update(des,
    ec = as.numeric(fpg_or_dx == 1 & treated_any & !is.na(hba1c) & hba1c < 7),
    ec_non_fonasa = as.numeric(fpg_or_dx == 1 & treated_any & !is.na(hba1c) & hba1c < 7 & insurance != "FONASA"),
    ec_isapre = as.numeric(fpg_or_dx == 1 & treated_any & !is.na(hba1c) & hba1c < 7 & insurance == "ISAPRE"),
    ec_fonasa = as.numeric(fpg_or_dx == 1 & treated_any & !is.na(hba1c) & hba1c < 7 & insurance == "FONASA"))
  r <- survey::svyratio(~ec + ec_non_fonasa + ec_isapre + ec_fonasa, ~fpg_or_dx, des)
  n <- with(des$variables, c(sum(fpg_or_dx == 1), sum(fpg_or_dx == 1 & insurance != "FONASA"),
                             sum(fpg_or_dx == 1 & insurance == "ISAPRE"), sum(fpg_or_dx == 1 & insurance == "FONASA")))
  e <- unname(stats::coef(r)); se <- unname(survey::SE(r))
  data.frame(quantity = c("national_ec", "ec_non_fonasa", "ec_isapre", "ec_fonasa"),
             n_with_diabetes = n, estimate = e, se = se,
             lower = pmax(e - 1.96 * se, 0), upper = e + 1.96 * se,
             method = "ENS direct, linearised", stringsAsFactors = FALSE)
}

# -------------------------------------------------------------------------
# estimate_ens_missing_hba1c(): sensitivity of the 2017 national estimate to
# people with diabetes who have no HbA1c result (counted as not controlled in
# the primary analysis). National effective coverage is the share treated
# (known for everyone) multiplied by the share with HbA1c < 7% among people
# treated. Only that second factor changes:
#   primary : no result = not controlled (identical to bootstrap_national_ec())
#   ipw     : people treated with a result, weighted by the inverse of their
#             probability of having one; survey-weighted logistic model among all
#             people with diabetes, with age group, sex, diagnosis, treatment and
#             insurer (missing at random given these)
#   all_controlled : no result = controlled (upper bound)
# The programme's share divides the programme count of 2017 by people treated
# and controlled. rem_2017: list(population, controlled), ages 15-79.
# Intervals: Rao-Wu bootstrap with the seed of the primary one; the logistic
# model is refitted in every replicate.
# -------------------------------------------------------------------------
estimate_ens_missing_hba1c <- function(ens, rem_2017, reps = 1000, seed = 20261221) {
  d <- ens_design(ens)$variables
  d <- d[!is.na(d$fpg_or_dx), ]
  W <- d$weight * cbind(1, rao_wu_multipliers(d$strata, d$psu, reps, seed))
  total <- colSums(W)
  i <- d$fpg_or_dx == 1
  d <- d[i, ]; W <- W[i, , drop = FALSE]
  d$measured <- as.numeric(!is.na(d$hba1c))
  low <- as.numeric(d$measured == 1 & d$hba1c < 7)
  X <- stats::model.matrix(~factor(age_lower) + sex + dx + treated_any + insurance, d)
  tr <- d$treated_any
  one <- function(w) {
    fit <- suppressWarnings(stats::glm.fit(X, d$measured, weights = w / mean(w), family = stats::quasibinomial()))
    if (!fit$converged) return(rep(NA_real_, 4))
    k <- tr & d$measured == 1
    v <- w / fit$fitted.values
    treated <- sum(w[tr]) / sum(w)
    c(sum(w * d$measured) / sum(w), sum(w[tr] * low[tr]) / sum(w),
      treated * sum(v[k] * low[k]) / sum(v[k]),
      sum(w[tr] * (low[tr] == 1 | d$measured[tr] == 0)) / sum(w))
  }
  r <- apply(W, 2, one)
  if (anyNA(r[, 1])) stop("The model for having an HbA1c result did not converge", call. = FALSE)
  n <- sweep(r[2:4, ], 2, colSums(W) / total * rem_2017$population, "*")   # people treated and controlled
  r <- rbind(r, rem_2017$controlled / n)
  q <- apply(r[, -1], 1, stats::quantile, probs = c(0.025, 0.975), names = FALSE, na.rm = TRUE)
  data.frame(quantity = c("hba1c_measured", rep(c("national_ec", "programme_share"), each = 3)),
             missing_hba1c = c(NA, rep(c("primary", "ipw", "all_controlled"), 2)),
             estimate = r[, 1], lower = q[1, ], upper = q[2, ],
             n_with_diabetes = nrow(d), n_measured = sum(d$measured),
             n_treated = sum(tr), n_treated_measured = sum(tr & d$measured == 1),
             reps_converged = sum(!is.na(r[1, -1])), stringsAsFactors = FALSE)
}
