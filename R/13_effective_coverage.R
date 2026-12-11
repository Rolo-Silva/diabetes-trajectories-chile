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
#   - ENS 2016-17 microdata (.sav, epi.minsal.cl). ENS 2009-10 microdata
#     when available; until then the 2010 wave is bridged from the published
#     age-group figures (data/ens_published_prevalence.csv)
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
#   - bridge_ens_2010()            2010 wave from published figures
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
# by MINSAL with the same definition). The slide text defines "sospecha de
# diabetes" as fasting glucose >= 126, but the 2016-17 microdata give 5.5%
# (ages 15+) for glucose alone and 11.9-12.7% for glucose >= 126 or
# self-reported diagnosis (without / with diagnosis only in pregnancy), so
# the official 12.3% includes self-report. Stored as definition "official".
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
#   di7_2 (insulin, 2); as5_1 (health insurance, household roster line 1,
#   read as the respondent: 1-5 FONASA, 6 armed forces, 7 ISAPRE, 8 none,
#   9 other); design Conglomerado, Estrato.
# Weight: Fexp_F1F2EX1p_Corr, the manual's weight for questionnaire F1
# crossed with laboratory exam Ex1 (Glucosa, Hemoglobina_A1C).
read_ens_2017 <- function(path) {
  vars <- c("Edad", "Sexo", "Glucosa", "aux_Hemoglobina_A1C", "di3", "di4", "di7_1", "di7_2",
            "as5_1", "Region", "Conglomerado", "Estrato", "Fexp_F1F2EX1p_Corr")
  d <- haven::read_sav(path, col_select = dplyr::all_of(vars))
  d <- as.data.frame(lapply(d, function(x) as.numeric(haven::zap_labels(x))))
  dx <- d$di3 %in% 1 & !(d$di4 %in% 1)
  data.frame(
    age = d$Edad, sex = ifelse(d$Sexo == 1, "men", "women"),
    fpg = d$Glucosa, hba1c = d$aux_Hemoglobina_A1C,
    dx = dx,
    medicated = dx & (d$di7_1 %in% 1 | d$di7_2 %in% 2),
    insurance = ifelse(d$as5_1 %in% 1:5, "FONASA", ifelse(d$as5_1 %in% 7, "ISAPRE", "Other or none")),
    ens_region = d$Region,
    weight = d$Fexp_F1F2EX1p_Corr, strata = d$Estrato, psu = d$Conglomerado,
    stringsAsFactors = FALSE
  )
}

# Analysis sample: lab weight present, ages 15-79; a person without a
# glucose value counts for fpg_or_dx only if diagnosed (else NA, dropped).
# Definitions: fpg_or_dx (glucose >= 126 or diagnosis outside pregnancy;
# primary) and fpg_only (glucose >= 126; the official indicator).
ens_design <- function(ens, age_min = 15, age_max = 79) {
  d <- ens[!is.na(ens$weight) & ens$weight > 0 & ens$age >= age_min & ens$age <= age_max, ]
  d$fpg_only  <- as.numeric(d$fpg >= 126)                                 # NA without glucose
  d$fpg_or_dx <- ifelse(d$dx, 1, as.numeric(d$fpg >= 126))                # NA only if no glucose and no diagnosis
  d$age_lower <- ens_age_groups[findInterval(d$age, ens_age_groups)]
  options(survey.lonely.psu = "adjust")
  survey::svydesign(ids = ~psu, strata = ~strata, weights = ~weight, data = d, nest = TRUE)
}

estimate_ens_prevalence <- function(ens, wave_year) {
  des <- ens_design(ens)
  d <- des$variables
  out <- lapply(c("fpg_or_dx", "fpg_only"), function(def) {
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
  attr(out, "crude") <- sapply(c("fpg_or_dx", "fpg_only"), function(def) {
    m <- survey::svymean(stats::as.formula(paste0("~", def)), des, na.rm = TRUE)
    c(prevalence = unname(stats::coef(m)), se = unname(survey::SE(m)))
  })
  out
}

# estimate_ens_cascade(): among people with diabetes (fpg_or_dx), ages
# 15-79, overall and by insurance: aware (diagnosis), medicated, HbA1c
# measured, HbA1c < 7% among all with diabetes (unmeasured counted as not
# controlled) and among the measured. "HbA1c < 7% / all with diabetes" is
# the survey's own crude effective coverage, all sectors.
estimate_ens_cascade <- function(ens) {
  des <- ens_design(ens)
  des <- subset(des, !is.na(fpg_or_dx) & fpg_or_dx == 1)
  des <- stats::update(des,
                       hba1c_measured = as.numeric(!is.na(hba1c)),
                       controlled = as.numeric(!is.na(hba1c) & hba1c < 7),
                       aware = as.numeric(dx), medicated_n = as.numeric(medicated))
  f <- ~aware + medicated_n + hba1c_measured + controlled
  one <- function(des, group) {
    e <- survey::svymean(f, des)
    m <- survey::svymean(~controlled, subset(des, hba1c_measured == 1))
    data.frame(group = group, n = nrow(des$variables),
               indicator = c("aware", "medicated", "hba1c_measured", "controlled_all", "controlled_among_measured"),
               estimate = c(unname(stats::coef(e)), unname(stats::coef(m))),
               se = c(unname(survey::SE(e)), unname(survey::SE(m))), stringsAsFactors = FALSE)
  }
  out <- one(des, "All")
  for (g in c("FONASA", "ISAPRE")) out <- rbind(out, one(subset(des, insurance == g), g))
  out$lower <- pmax(out$estimate - 1.96 * out$se, 0)
  out$upper <- pmin(out$estimate + 1.96 * out$se, 1)
  out
}

# bridge_ens_2010(): 2010 wave of the microdata definition (fpg_or_dx) when
# only the published 2009-10 figures exist (official definition, both sexes,
# by age group): 2010(sex, age) = published 2010(age) x microdata 2017(sex,
# age) / published 2017(age). Keeps the published age-specific change and
# the 2017 sex pattern; assumes the sex ratio did not change. No standard
# errors. Replace with ENS 2009-10 microdata when available. fpg_only has
# no 2010 value (only flat2017 is then produced for it).
bridge_ens_2010 <- function(published, prev2017) {
  pub <- published[published$definition == "official", ]
  p10 <- pub[pub$wave_year == 2010, c("age_lower", "age_upper", "prevalence")]
  p17 <- pub[pub$wave_year == 2017, c("age_lower", "prevalence")]
  names(p17)[2] <- "pub17"
  m <- prev2017[prev2017$definition == "fpg_or_dx", c("sex", "age_lower", "prevalence")]
  names(m)[3] <- "micro17"
  b <- merge(merge(m, p17, by = "age_lower"), p10, by = "age_lower")
  data.frame(wave_year = 2010, sex = b$sex, age_lower = b$age_lower, age_upper = b$age_upper,
             definition = "fpg_or_dx", prevalence = pmin(b$prevalence * b$micro17 / b$pub17, 1),
             se = NA_real_, n = NA_real_,
             source = "ENS 2009-10 published x (2017 microdata / 2017 published), bridged",
             stringsAsFactors = FALSE)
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
#              when every row has a standard error)
# With no 2010 row for a definition, only flat2017 is returned.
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
  if (!any(p$wave_year == w1)) {
    return(do.call(rbind, lapply(seq_len(nrow(key)), function(i) {
      data.frame(year = years, sex = key$sex[i], age_lower = key$age_lower[i], age_upper = key$age_upper[i],
                 scenario = "flat2017", definition = definition,
                 prevalence = p$prevalence[p$sex == key$sex[i] & p$age_lower == key$age_lower[i] & p$wave_year == w2],
                 stringsAsFactors = FALSE)
    })))
  }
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
