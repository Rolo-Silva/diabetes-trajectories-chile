# R/00_data.R
# -------------------------------------------------------------------------
# Data construction for the municipal coverage analysis (2011-2023), built
# from the verified copy of the DEIS REM series P files (SERIES REM folder,
# with manifest.csv). Rebuilt after the December 2026 input audit:
#
#   1. Every yearly file is checked against manifest.csv (MD5) before use,
#      so the run fails if a file is not the verified DEIS release.
#   2. A (year, health service) whose December cut holds fewer than half the
#      establishments of its June cut is taken from June instead (flagged).
#      In 2011-2023 this applies only to Coquimbo 2017 (11 of 139). The
#      undocumented datosf_2017.xlsx patch is no longer used.
#   3. Glycaemic control is restricted to ages 15-79 from 2014, when the age
#      columns exist: from 2017 the HbA1c < 7% row excludes people aged 80+
#      (they move to P4200200, HbA1c < 8%) while the denominator keeps them.
#      2011-2013 have no 80+ column (last band is 70+), so all ages are used
#      there (flagged); in 2014-2016 the two definitions differ by ~1 point.
#   4. Screening coverage is also computed among establishments that report a
#      fundus row (drsc_reporting), because an absent row is summed as zero.
#   5. Cells are parsed as numbers (a decimal cell is rounded and flagged,
#      not turned into NA).
#   6. The subject id is the numeric comuna code, so classes are joined to
#      municipalities by code only (the published run joined classes fitted
#      on an older data version by a position-based id).
#
# Functions:
#   - rem_p4_codes, rem_p4_files():   codes used; manifest check and paths
#   - read_rem_p4():                  one yearly file, P4 rows only
#   - build_p4_establishments():      establishment-level rows, both cuts
#   - select_cut():                   December, or June where December is
#                                     incomplete
#   - harmonise_comuna():             DPA2018 code harmonisation
#   - make_coverage_data():           municipality-year indicators and the
#                                     published exclusion rules
# -------------------------------------------------------------------------

rem_p4_codes <- c(
  registrations = "P4150602",   # people with diabetes under control (PSCV)
  hba1c_below_7 = "P4180300",   # HbA1c < 7%
  hba1c_below_8 = "P4200200",   # HbA1c < 8% in people aged 80+ (from 2017)
  fundus_2011   = "P4190400",   # with fundus examination (2011 code)
  fundus        = "P4190950"    # with fundus examination (2012 onwards)
)

# Columns of the age bands, 2014 onwards: 14 pairs (men, women), cols 4-31;
# cols 30-31 are ages 80+. Checked against the 2014-2023 files (the bands sum
# to col01 nationally) and the 2011 dictionary (no 80+ band before 2014).
age_cols_15_79 <- sprintf("col%02d", 4:29)
age_cols_80    <- sprintf("col%02d", 30:31)
first_year_age_bands <- 2014


# -------------------------------------------------------------------------
# rem_p4_files()
# Paths of the P files for the requested years, after checking each against
# manifest.csv of the SERIES REM folder (series "P"). Stops on any mismatch.
# -------------------------------------------------------------------------

rem_p4_files <- function(rem_dir, years) {
  manifest_path <- file.path(rem_dir, "manifest.csv")
  if (!file.exists(manifest_path)) stop("manifest.csv not found in ", rem_dir, call. = FALSE)
  manifest <- utils::read.csv(manifest_path, colClasses = "character")
  manifest <- manifest[manifest$series == "P" & manifest$year %in% years, ]
  missing_years <- setdiff(as.character(years), manifest$year)
  if (length(missing_years)) stop("No manifest entry for P ", paste(missing_years, collapse = ", "), call. = FALSE)
  manifest$full_path <- file.path(rem_dir, manifest$path)
  manifest$md5_found <- unname(tools::md5sum(manifest$full_path))
  bad <- is.na(manifest$md5_found) | manifest$md5_found != manifest$md5
  if (any(bad)) {
    stop("Files differ from manifest.csv: ", paste(manifest$path[bad], collapse = ", "), call. = FALSE)
  }
  manifest[order(as.integer(manifest$year)),
           c("year", "path", "full_path", "md5", "deis_member_timestamp", "preliminary_lt12m")]
}


# -------------------------------------------------------------------------
# read_rem_p4()
# Reads one yearly P file, whatever its release format (quoted or not,
# 57 or 62 fields, BOM, CRLF), keeping only the rows of rem_p4_codes.
# Everything is read as character first so that nothing is guessed.
# -------------------------------------------------------------------------

read_rem_p4 <- function(path, codes = rem_p4_codes) {
  lines <- readLines(path, warn = FALSE, encoding = "latin1")
  lines <- sub("\r$", "", lines)
  lines[1] <- sub("^﻿", "", sub("^\xef\xbb\xbf", "", lines[1], useBytes = TRUE))
  keep <- grepl(paste0(";\"?(", paste(codes, collapse = "|"), ")\"?;"), lines, useBytes = TRUE)
  x <- utils::read.table(text = c(lines[1], lines[keep]), sep = ";", header = TRUE, quote = "\"",
                         colClasses = "character", fill = TRUE, comment.char = "",
                         na.strings = character(0), check.names = FALSE)
  names(x) <- tolower(gsub("[^A-Za-z0-9]", "", names(x)))
  cols <- sprintf("col%02d", 1:50)
  need <- c("mes", "ano", "idservicio", "idestablecimiento", "codigoprestacion", "idcomuna", cols[1:35])
  miss <- setdiff(need, names(x))
  if (length(miss)) stop(basename(path), ": columns not found: ", paste(miss, collapse = ", "), call. = FALSE)
  for (c in intersect(cols, names(x))) x[[c]] <- parse_rem_number(x[[c]])
  out <- data.frame(
    year           = as.integer(x$ano),
    month          = as.integer(x$mes),
    service        = as.integer(x$idservicio),
    establishment  = gsub("[^0-9]", "", x$idestablecimiento),
    code           = x$codigoprestacion,
    id_comuna_raw  = sprintf("%05d", as.integer(x$idcomuna)),
    x[intersect(cols, names(x))],
    decimal_cell   = rowSums(as.matrix(x[intersect(cols, names(x))]) != round(as.matrix(x[intersect(cols, names(x))]))) > 0,
    stringsAsFactors = FALSE
  )
  out
}

# Number parser: blank is 0, a decimal comma or point is read and kept.
parse_rem_number <- function(v) {
  v <- trimws(v)
  v[v == ""] <- "0"
  n <- suppressWarnings(as.numeric(sub(",", ".", v, fixed = TRUE)))
  if (any(is.na(n))) stop("Unreadable REM cell(s): ", paste(utils::head(unique(v[is.na(n)])), collapse = ", "), call. = FALSE)
  n
}


# -------------------------------------------------------------------------
# build_p4_establishments()
# Reads every yearly file listed by rem_p4_files() and keeps June and
# December rows. Decimal cells are rounded; their number is reported.
# -------------------------------------------------------------------------

build_p4_establishments <- function(files) {
  est <- do.call(rbind, lapply(files$full_path, read_rem_p4))
  est <- est[est$month %in% c(6, 12), ]
  n_dec <- sum(est$decimal_cell)
  if (n_dec > 0) message("[data] ", n_dec, " row(s) with a decimal cell, rounded: ",
                         paste(unique(paste(est$year[est$decimal_cell], est$establishment[est$decimal_cell])), collapse = "; "))
  cols <- grep("^col[0-9]{2}$", names(est), value = TRUE)
  est[cols] <- lapply(est[cols], round)
  # DEIS files hold a few repeated establishment-code rows. Exact copies are
  # dropped; for conflicting copies the row with the largest total is kept
  # (summing them would double count). Both are reported.
  exact <- duplicated(est[setdiff(names(est), "decimal_cell")])
  if (any(exact)) message("[data] ", sum(exact), " exact duplicate row(s) dropped")
  est <- est[!exact, ]
  est <- est[order(-est$col01), ]
  key <- est[c("year", "month", "establishment", "code")]
  conflict <- duplicated(key)
  if (any(conflict)) message("[data] ", sum(conflict), " conflicting duplicate row(s), largest total kept: ",
                             paste(unique(paste(est$year[conflict], est$month[conflict], est$establishment[conflict], est$code[conflict])), collapse = "; "))
  est <- est[!conflict, ]
  est[order(est$year, est$month, est$establishment, est$code), ]
}


# -------------------------------------------------------------------------
# select_cut()
# December rows, except for a (year, service) whose December cut has fewer
# than `min_ratio` of its June establishments with registrations; those take
# the June rows and are flagged (cut = 6).
# -------------------------------------------------------------------------

select_cut <- function(est, min_ratio = 0.5) {
  reg <- est[est$code == rem_p4_codes[["registrations"]] & est$col01 > 0, ]
  n_est <- stats::aggregate(establishment ~ year + service + month, data = reg, FUN = length)
  wide <- stats::reshape(n_est, idvar = c("year", "service"), timevar = "month", direction = "wide")
  names(wide) <- sub("establishment\\.", "n_", names(wide))
  if (!"n_6" %in% names(wide)) wide$n_6 <- NA_integer_
  if (!"n_12" %in% names(wide)) wide$n_12 <- NA_integer_
  wide$n_12[is.na(wide$n_12)] <- 0
  swap <- wide[!is.na(wide$n_6) & wide$n_12 < min_ratio * wide$n_6, c("year", "service", "n_6", "n_12")]
  key <- paste(est$year, est$service)
  use_june <- key %in% paste(swap$year, swap$service)
  out <- est[(est$month == 12 & !use_june) | (est$month == 6 & use_june), ]
  out$cut <- ifelse(use_june[(est$month == 12 & !use_june) | (est$month == 6 & use_june)], 6L, 12L)
  attr(out, "june_substitutions") <- swap
  if (nrow(swap)) message("[data] June cut used for: ",
                          paste(sprintf("%d service %d (December %d of June %d establishments)",
                                        swap$year, swap$service, swap$n_12, swap$n_6), collapse = "; "))
  out
}


# -------------------------------------------------------------------------
# harmonise_comuna()
# Maps pre-2018 comuna codes to 2018 codes (Nuble) with DPA2018 and attaches
# names, region and health service. Stops if any code is left unmatched.
# -------------------------------------------------------------------------

harmonise_comuna <- function(est, dpa_data) {
  map <- dpa_data[dpa_data$id_comuna != dpa_data$id_comuna2, c("id_comuna", "id_comuna2")]
  est$id_comuna <- ifelse(est$id_comuna_raw %in% map$id_comuna,
                          map$id_comuna2[match(est$id_comuna_raw, map$id_comuna)], est$id_comuna_raw)
  lookup <- unique(dpa_data[c("id_comuna2", "comuna", "region2", "id_region2", "servicio_salud", "id_servicio2")])
  names(lookup) <- c("id_comuna", "comuna", "region", "id_region", "servicio_salud", "id_servicio")
  if (anyDuplicated(lookup$id_comuna)) stop("DPA lookup has duplicated comuna codes", call. = FALSE)
  out <- merge(est, lookup, by = "id_comuna", all.x = TRUE)
  if (any(is.na(out$comuna))) {
    stop("Comuna codes not in DPA2018: ", paste(unique(out$id_comuna[is.na(out$comuna)]), collapse = ", "), call. = FALSE)
  }
  out
}


# -------------------------------------------------------------------------
# make_coverage_data()
# Aggregates to municipality x year and computes the indicators:
#   drsc            fundus / registrations (all establishments; as published)
#   drsc_reporting  fundus / registrations of establishments with a fundus row
#   dgcc            HbA1c < 7% / registrations, ages 15-79 from 2014,
#                   all ages in 2011-2013 (egcc_all_ages_flag = TRUE)
#   dgcc_all_ages   HbA1c < 7% / registrations, all ages (as published)
# Then applies the published exclusion rules (pooled lowest quintile of
# registrations; municipalities with fewer than two remaining years; DRSC
# truncated at 1). `q1_exclusion = FALSE` keeps every municipality-year.
# Column names follow the published coverage_data so that downstream
# targets run unchanged.
# -------------------------------------------------------------------------

make_coverage_data <- function(est, q1_exclusion = TRUE) {
  cd <- rem_p4_codes
  s <- function(x, cols) if (nrow(x)) sum(as.matrix(x[cols])) else 0
  key <- paste(est$year, est$establishment)
  has_fundus <- unique(key[est$code %in% cd[c("fundus", "fundus_2011")]])
  est$reports_fundus <- key %in% has_fundus

  groups <- split(est, list(est$year, est$id_comuna), drop = TRUE)
  rows <- lapply(groups, function(g) {
    reg <- g[g$code == cd[["registrations"]], ]
    hb  <- g[g$code == cd[["hba1c_below_7"]], ]
    fo  <- g[g$code %in% cd[c("fundus", "fundus_2011")], ]
    y   <- g$year[1]
    age <- y >= first_year_age_bands
    data.frame(
      ano = y, id_comuna = g$id_comuna[1], comuna = g$comuna[1], id_region = g$id_region[1],
      region = g$region[1], servicio_salud = g$servicio_salud[1], id_servicio = g$id_servicio[1],
      cut = min(g$cut),
      dm = s(reg, "col01"),
      dm_fo = if (nrow(fo)) s(fo, "col01") else NA_real_,
      dm_reporting_fundus = s(reg[reg$reports_fundus, ], "col01"),
      dm_hg_menor7_all_ages = if (nrow(hb)) s(hb, "col01") else NA_real_,
      dm_15_79 = if (age) s(reg, age_cols_15_79) else NA_real_,
      dm_hg_menor7_15_79 = if (age && nrow(hb)) s(hb, age_cols_15_79) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  coverage <- do.call(rbind, rows)
  rownames(coverage) <- NULL

  coverage <- coverage |>
    dplyr::filter(dm > 0) |>
    dplyr::mutate(
      zona = dplyr::case_when(
        region %in% c("De Arica y Parinacota", "De Tarapacá", "De Antofagasta", "De Atacama", "De Coquimbo") ~ 1,
        region %in% c("De Valparaíso", "Metropolitana de Santiago", "Del Libertador B. O'Higgins", "Del Maule") ~ 2,
        TRUE ~ 3
      ),
      egcc_all_ages_flag = ano < first_year_age_bands,
      dm_hg_menor7       = dplyr::if_else(egcc_all_ages_flag, dm_hg_menor7_all_ages, dm_hg_menor7_15_79),
      dm_coverage        = dplyr::if_else(egcc_all_ages_flag, dm_hg_menor7_all_ages / dm, dm_hg_menor7_15_79 / dm_15_79),
      dm_coverage_all_ages = dm_hg_menor7_all_ages / dm,
      drs_coverage       = dm_fo / dm,
      drs_coverage_reporting = dplyr::if_else(dm_reporting_fundus > 0, dm_fo / dm_reporting_fundus, NA_real_),
      # Counts for binomial models: numerator capped at the denominator, as
      # the proportions are truncated at 1 below.
      dgcc_den = dplyr::if_else(egcc_all_ages_flag, dm, dm_15_79),
      dgcc_num = pmin(dm_hg_menor7, dgcc_den),
      drsc_den = dm,
      drsc_num = pmin(dm_fo, dm),
      drsc_reporting_den = dplyr::if_else(dm_reporting_fundus > 0, dm_reporting_fundus, NA_real_),
      drsc_reporting_num = pmin(dm_fo, drsc_reporting_den),
      # Flags for sensitivity analyses
      reporting_share = dm_reporting_fundus / dm,     # registrants in establishments with a fundus row
      full_reporting  = !is.na(reporting_share) & reporting_share >= 1,
      june_cut        = cut == 6L,                    # June used instead of December (select_cut)
      post2017        = as.integer(ano >= 2017L)
    )

  if (q1_exclusion) {
    coverage <- coverage |>
      dplyr::mutate(quintil_dm_category = cut(
        dm, breaks = stats::quantile(dm, probs = seq(0, 1, 0.2), na.rm = TRUE),
        labels = c("Q1", "Q2", "Q3", "Q4", "Q5"), include.lowest = TRUE)) |>
      dplyr::filter(quintil_dm_category != "Q1")
  }

  coverage |>
    dplyr::mutate(drs_coverage = pmin(drs_coverage, 1), drs_coverage_reporting = pmin(drs_coverage_reporting, 1)) |>
    dplyr::arrange(ano, comuna) |>
    dplyr::mutate(comuna2 = match(comuna, unique(comuna)), ano2 = ano - 2011) |>
    dplyr::group_by(id_comuna) |>
    dplyr::filter(dplyr::n() >= 2) |>
    dplyr::ungroup() |>
    dplyr::arrange(id_comuna, ano) |>
    dplyr::mutate(
      year = ano - 2011L,
      # The subject key is the comuna code itself (e.g. 5101 for 05101), never
      # a row or sort position: fitted classes (pprob$id) then map back to the
      # right municipality whatever data version or filter produced them.
      id   = as.integer(id_comuna),
      covid2020 = as.integer(ano == 2020L),
      drsc = drs_coverage,
      drsc_reporting = drs_coverage_reporting,
      dgcc = dm_coverage,
      dgcc_all_ages = dm_coverage_all_ages
    )
}
