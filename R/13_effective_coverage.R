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
# Inputs other than REM (downloaded by hand; see RUNNING.md, section 7):
#   - ENS 2009-10 and 2016-17 microdata (epi.minsal.cl), or, until then,
#     data/ens_published_prevalence.csv (official age-group figures)
#   - INE population estimates and projections by comuna, sex and age
#   - optional: FONASA beneficiaries by region, sex and age group
#
# Functions:
#   - p4_age_columns()             age-band columns of P4 (2014 onwards)
#   - make_p4_region_cascade()     REM numerators by region x year x band
#   - read_ens_published()         published ENS age-group prevalence
#   - estimate_ens_prevalence()    age-sex prevalence from ENS microdata
#   - interpolate_prevalence()     prevalence for each year (scenarios)
#   - read_ine_population()        INE projections to region x year x band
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
# (Aug 2016 - Mar 2017). Placed at 2010 and 2017 for interpolation.
#
# read_ens_published(): official age-group figures, both sexes pooled
# (ENS 2016-17 first results, MINSAL Nov 2017; "sospecha de diabetes" =
# fasting glucose >= 126 mg/dl only). Used only until the microdata are in;
# it undercounts treated people whose fasting glucose is < 126.
# -------------------------------------------------------------------------

read_ens_published <- function(path) {
  x <- utils::read.csv(path, stringsAsFactors = FALSE, comment.char = "#")
  need <- c("wave_year", "age_lower", "age_upper", "sex", "definition", "prevalence", "source")
  miss <- setdiff(need, names(x))
  if (length(miss)) stop(path, ": missing columns ", paste(miss, collapse = ", "), call. = FALSE)
  x
}

# estimate_ens_prevalence(): survey-weighted prevalence by wave x sex x age
# group from the microdata. `vars` maps the role of each variable to its
# name in that wave's file; the names must be taken from the ENS codebook
# (ens_variable_map in _targets.R stops if one is missing). Definitions:
#   fpg_or_dx  fasting glucose >= 126 mg/dl or self-reported medical
#              diagnosis (excluding diagnosis only in pregnancy)  [primary]
#   fpg_only   fasting glucose >= 126 mg/dl (the official ENS indicator)
# Age groups match the REM bands, collapsed to 15-24, 25-44, 45-64, 65-79
# (ENS cells by five-year band and sex are too small).
# Variance: linearised, strata and PSU from the design (survey package).

estimate_ens_prevalence <- function(data, vars, wave_year,
                                    groups = c(15, 25, 45, 65, 80)) {
  miss <- setdiff(unlist(vars), names(data))
  if (length(miss)) stop("ENS ", wave_year, ": variables not found: ", paste(miss, collapse = ", "),
                         ". Check names against the codebook.", call. = FALSE)
  d <- data.frame(
    age    = as.numeric(data[[vars$age]]),
    sex    = ifelse(as.integer(data[[vars$sex]]) == vars$sex_men_code, "men", "women"),
    fpg    = as.numeric(data[[vars$fasting_glucose]]),
    dx     = as.integer(data[[vars$self_report_dx]]) %in% vars$self_report_yes_codes,
    weight = as.numeric(data[[vars$lab_weight]]),
    strata = data[[vars$strata]],
    psu    = data[[vars$psu]]
  )
  d <- d[!is.na(d$weight) & d$weight > 0 & !is.na(d$fpg) & d$age >= min(groups) & d$age < max(groups), ]
  d$fpg_only  <- as.numeric(d$fpg >= 126)
  d$fpg_or_dx <- as.numeric(d$fpg >= 126 | d$dx)
  d$age_lower <- groups[findInterval(d$age, groups)]
  options(survey.lonely.psu = "adjust")
  des <- survey::svydesign(ids = ~psu, strata = ~strata, weights = ~weight, data = d, nest = TRUE)
  out <- lapply(c("fpg_or_dx", "fpg_only"), function(def) {
    e <- survey::svyby(stats::as.formula(paste0("~", def)), ~sex + age_lower, des, survey::svymean)
    data.frame(wave_year = wave_year, sex = e$sex, age_lower = e$age_lower,
               age_upper = groups[match(e$age_lower, groups) + 1] - 1, definition = def,
               prevalence = e[[def]], se = e$se,
               n = as.vector(table(d$sex, d$age_lower)[cbind(e$sex, as.character(e$age_lower))]),
               source = paste("ENS", wave_year, "microdata"), stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}


# -------------------------------------------------------------------------
# interpolate_prevalence()
# Prevalence for every year in `years`, per sex x age group. Scenarios:
#   linear     linear between 2010 and 2017, constant outside   [primary]
#   flat2017   2017 value for every year
#   flat2010   2010 value for every year
#   extrap     linear between 2010 and 2017, extrapolated after 2017
#              with the same slope (bounded to [0, 1])
#   ci_low / ci_high  linear, with each wave at its 95% CI bound (only
#              when se is available)
# A row with sex "both" is applied to men and women alike.
# -------------------------------------------------------------------------

interpolate_prevalence <- function(prev, years, definition, w1 = 2010, w2 = 2017) {
  p <- prev[prev$definition == definition, ]
  if (!nrow(p)) stop("No prevalence rows for definition ", definition, call. = FALSE)
  if (any(p$sex == "both")) {
    both <- p[p$sex == "both", ]
    p <- rbind(p[p$sex != "both", ], transform(both, sex = "men"), transform(both, sex = "women"))
  }
  if (!"se" %in% names(p)) p$se <- NA_real_
  key <- unique(p[c("sex", "age_lower", "age_upper")])
  scen <- c("linear", "flat2017", "flat2010", "extrap",
            if (all(!is.na(p$se))) c("ci_low", "ci_high"))
  out <- list()
  for (i in seq_len(nrow(key))) {
    k <- p[p$sex == key$sex[i] & p$age_lower == key$age_lower[i], ]
    a <- k$prevalence[k$wave_year == w1]; b <- k$prevalence[k$wave_year == w2]
    sa <- k$se[k$wave_year == w1]; sb <- k$se[k$wave_year == w2]
    if (length(a) != 1 || length(b) != 1) stop("Need one value per wave for ", key$sex[i], " ", key$age_lower[i], call. = FALSE)
    for (s in scen) {
      va <- a; vb <- b
      if (s == "ci_low")  { va <- a - 1.96 * sa; vb <- b - 1.96 * sb }
      if (s == "ci_high") { va <- a + 1.96 * sa; vb <- b + 1.96 * sb }
      t <- (years - w1) / (w2 - w1)
      v <- switch(s,
        linear = , ci_low = , ci_high = va + (vb - va) * pmin(pmax(t, 0), 1),
        flat2017 = rep(b, length(years)),
        flat2010 = rep(a, length(years)),
        extrap   = a + (b - a) * pmax(t, 0)
      )
      out[[length(out) + 1]] <- data.frame(year = years, sex = key$sex[i], age_lower = key$age_lower[i],
                                           age_upper = key$age_upper[i], scenario = s,
                                           prevalence = pmin(pmax(v, 0), 1), stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, out)
}


# -------------------------------------------------------------------------
# read_ine_population()
# INE "estimaciones y proyecciones de población" by comuna, sex and single
# year of age, one column per year ("Poblacion 2002" ... ). Column names are
# matched by pattern because they differ between releases. Comunas are mapped
# to 2018 regions with DPA2018 (codes before and after the Nuble split).
# Returns region x year x sex x age (single years) population.
# -------------------------------------------------------------------------

read_ine_population <- function(path, dpa_data, years, sheet = 1) {
  x <- as.data.frame(readxl::read_excel(path, sheet = sheet))
  nm <- names(x)
  plain <- tolower(stringi::stri_trans_general(nm, "Latin-ASCII"))
  pop_cols <- nm[grepl("^poblacion ?[0-9]{4}$", plain)]
  sex_col  <- nm[grepl("^sexo", plain)][1]
  age_col  <- nm[grepl("^edad$", plain)][1]
  com_col  <- nm[plain == "comuna"][1]
  if (!length(pop_cols) || anyNA(c(sex_col, age_col, com_col))) {
    stop(basename(path), ": expected columns Comuna, Sexo, Edad, Poblacion <year>; found ",
         paste(nm, collapse = ", "), call. = FALSE)
  }
  pop_years <- as.integer(sub(".*([0-9]{4})$", "\\1", plain[match(pop_cols, nm)]))
  keep <- pop_years %in% years
  if (!all(years %in% pop_years)) stop("Population years missing: ", paste(setdiff(years, pop_years), collapse = ", "), call. = FALSE)
  code <- sprintf("%05d", as.integer(x[[com_col]]))
  map <- unique(rbind(
    data.frame(code = sprintf("%05d", as.integer(dpa_data$id_comuna)), id_region = dpa_data$id_region2, region = dpa_data$region2),
    data.frame(code = sprintf("%05d", as.integer(dpa_data$id_comuna2)), id_region = dpa_data$id_region2, region = dpa_data$region2)
  ))
  map <- map[!duplicated(map$code), ]
  if (any(!code %in% map$code)) stop("Comuna codes not in DPA2018: ", paste(unique(code[!code %in% map$code]), collapse = ", "), call. = FALSE)
  sex <- ifelse(as.integer(x[[sex_col]]) == 1L, "men", "women")
  long <- do.call(rbind, lapply(which(keep), function(j) {
    data.frame(year = pop_years[j], id_region = map$id_region[match(code, map$code)],
               region = map$region[match(code, map$code)], sex = sex,
               age = as.integer(x[[age_col]]), population = as.numeric(x[[pop_cols[j]]]))
  }))
  stats::aggregate(population ~ year + id_region + region + sex + age, data = long, FUN = sum)
}

# Optional public-sector denominator: population x FONASA share of the
# region, sex and age group. `fonasa` must have year, id_region, sex,
# age_lower, age_upper and beneficiaries (FONASA open data, by hand).
apply_fonasa_share <- function(pop, fonasa) {
  pop$age_lower_f <- NA_real_
  for (i in seq_len(nrow(unique(fonasa[c("age_lower", "age_upper")])))) {
    g <- unique(fonasa[c("age_lower", "age_upper")])[i, ]
    pop$age_lower_f[pop$age >= g$age_lower & pop$age <= g$age_upper] <- g$age_lower
  }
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
# need = sum over sex x age group of prevalence x population (ages 15-79).
# Joins the REM numerators (ages 15-79, 2014 onwards). Returns region and
# national rows per year x scenario with:
#   need, in_care, controlled,
#   care_coverage      in_care / need
#   effective_coverage controlled / need
#   control_in_care    controlled / in_care (the chapter 1 EGCC, ages 15-79)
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
  need <- stats::aggregate(cbind(need, population) ~ year + id_region + region + scenario, data = m, FUN = sum)

  num <- stats::aggregate(cbind(in_care, controlled) ~ year + id_region, data = cascade$bands, FUN = sum)
  reg <- merge(need, num, by = c("year", "id_region"))
  nat <- stats::aggregate(cbind(need, population, in_care, controlled) ~ year + scenario, data = reg, FUN = sum)
  nat$id_region <- "00"; nat$region <- "Chile"
  out <- rbind(reg[names(nat)], nat)
  out$population_source  <- population_label
  out$care_coverage      <- out$in_care / out$need
  out$effective_coverage <- out$controlled / out$need
  out$control_in_care    <- out$controlled / out$in_care
  out$in_care_exceeds_need <- out$in_care > out$need
  out[order(out$scenario, out$id_region, out$year), ]
}
