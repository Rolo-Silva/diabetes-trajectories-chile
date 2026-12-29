# Tests of the REM reader (R/12_rem_p4.R) on a small synthetic REM file.
# Run from the repository root: testthat::test_dir("tests/testthat")

source(file.path("..", "..", "R", "12_rem_p4.R"), chdir = TRUE)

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
