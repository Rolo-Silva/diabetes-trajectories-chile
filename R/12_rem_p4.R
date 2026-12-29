# R/12_rem_p4.R
# -------------------------------------------------------------------------
# Reader of the verified copy of the DEIS REM series P files (SERIES REM
# folder, with manifest.csv), used by the effective-coverage targets.
#
#   1. Every yearly file is checked against manifest.csv (MD5) before use,
#      so the run fails if a file is not the verified DEIS release.
#   2. A (year, health service) whose December cut holds fewer than half the
#      establishments of its June cut is taken from June instead (flagged).
#   3. Glycaemic control is restricted to ages 15-79 from 2014, when the age
#      columns exist: from 2017 the HbA1c < 7% row excludes people aged 80+
#      while the denominator keeps them.
#   4. Cells are parsed as numbers (a decimal cell is rounded and flagged,
#      not turned into NA).
#
# Functions:
#   - rem_p4_codes, rem_p4_files():   codes used; manifest check and paths
#   - read_rem_p4():                  one yearly file, P4 rows only
#   - build_p4_establishments():      establishment-level rows, both cuts
#   - select_cut():                   December, or June where December is
#                                     incomplete
#   - harmonise_comuna():             DPA2018 code harmonisation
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
