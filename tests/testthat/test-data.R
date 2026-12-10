# Tests of the data construction (R/00_data.R) on a small synthetic REM file.
# Run from the repository root: testthat::test_dir("tests/testthat")

source(file.path("..", "..", "R", "00_data.R"), chdir = TRUE)

write_rem <- function(rows) {
  path <- tempfile(fileext = ".txt")
  header <- paste(c("Mes", "IdServicio", "Ano", "IdEstablecimiento", "CodigoPrestacion", "IdRegion", "IdComuna",
                    sprintf("Col%02d", 1:50)), collapse = ";")
  writeLines(c(header, rows), path)
  path
}
row <- function(mes, svc, est, code, comuna, total, bands = NULL) {
  cols <- rep("", 50)
  cols[1] <- total
  if (!is.null(bands)) cols[seq_along(bands) + 3] <- bands
  paste(c(mes, svc, 2017, est, code, 4, comuna, cols), collapse = ";")
}

test_that("decimal cells are read and blanks are zero", {
  p <- write_rem(c(row(12, 5, "05-100", "P4150602", "04101", "10,6")))
  x <- read_rem_p4(p)
  expect_equal(x$col01, 10.6)
  expect_true(x$decimal_cell)
  expect_equal(x$col02, 0)
})

test_that("June replaces an incomplete December service", {
  rows <- c(row(6, 5, "05-100", "P4150602", "04101", 10), row(6, 5, "05-101", "P4150602", "04101", 20),
            row(6, 5, "05-102", "P4150602", "04101", 30), row(12, 5, "05-100", "P4150602", "04101", 11),
            row(12, 6, "06-100", "P4150602", "05101", 40), row(6, 6, "06-100", "P4150602", "05101", 40))
  est <- read_rem_p4(write_rem(rows))
  sel <- select_cut(est)
  expect_equal(sum(sel$col01[sel$service == 5]), 60)
  expect_true(all(sel$cut[sel$service == 5] == 6))
  expect_true(all(sel$cut[sel$service == 6] == 12))
})

test_that("glycaemic control uses ages 15-79 from 2014 and all ages before", {
  bands_reg <- c(rep(1, 26), 5, 5)            # 26 in 15-79, 10 aged 80+
  bands_hb  <- c(rep(0.5, 26), 0, 0)          # 13 in 15-79, none 80+ (2017 layout)
  rows <- c(row(12, 5, "05-100", "P4150602", "04101", 36, bands_reg),
            row(12, 5, "05-100", "P4180300", "04101", 13, bands_hb),
            row(12, 5, "05-100", "P4190950", "04101", 9))
  est <- read_rem_p4(write_rem(rows))
  est$cut <- 12L; est$id_comuna <- est$id_comuna_raw; est$comuna <- "X"; est$id_region <- "04"
  est$region <- "De Coquimbo"; est$servicio_salud <- "Coquimbo"; est$id_servicio <- "05"
  cv <- make_coverage_data(est, q1_exclusion = FALSE)
  # one municipality-year is dropped by the two-year rule; check the indicator before it
  expect_equal(nrow(cv), 0)
  est2 <- rbind(est, transform(est, year = 2018L))
  cv <- make_coverage_data(est2, q1_exclusion = FALSE)
  expect_equal(cv$dgcc[1], 13 / 26)
  expect_equal(cv$dgcc_all_ages[1], 13 / 36)
  expect_equal(cv$drsc[1], 9 / 36)
})

test_that("the subject id is the comuna code, whatever the row order or filter", {
  rows <- c(row(12, 5, "05-100", "P4150602", "04101", 20), row(12, 5, "05-100", "P4190950", "04101", 5),
            row(12, 5, "05-200", "P4150602", "04102", 40), row(12, 5, "05-200", "P4190950", "04102", 10))
  est <- read_rem_p4(write_rem(rows))
  est$cut <- 12L; est$id_comuna <- est$id_comuna_raw; est$comuna <- ifelse(est$id_comuna == "04101", "A", "B")
  est$id_region <- "04"; est$region <- "De Coquimbo"; est$servicio_salud <- "Coquimbo"; est$id_servicio <- "05"
  est2 <- rbind(est, transform(est, year = 2018L))
  cv  <- make_coverage_data(est2, q1_exclusion = FALSE)
  cvr <- make_coverage_data(est2[rev(seq_len(nrow(est2))), ], q1_exclusion = FALSE)
  cvf <- make_coverage_data(est2[est2$id_comuna == "04102", ], q1_exclusion = FALSE)
  expect_equal(cv$id, as.integer(cv$id_comuna))
  expect_equal(sort(unique(cv$id)), c(4101L, 4102L))
  expect_equal(cvf$id[1], 4102L)
  expect_equal(cv[order(cv$id, cv$ano), c("id", "drsc")], cvr[order(cvr$id, cvr$ano), c("id", "drsc")],
               ignore_attr = TRUE)
  expect_equal(cv$drsc_num / cv$drsc_den, cv$drsc)
})
