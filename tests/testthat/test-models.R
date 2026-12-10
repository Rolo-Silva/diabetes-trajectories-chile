# Tests of the model grid, the class-key check and the clustered multinomial
# standard errors. Run from the repository root: testthat::test_dir("tests/testthat")

source(file.path("..", "..", "R", "08_lcmm_grid.R"), chdir = TRUE)
source(file.path("..", "..", "R", "05_multinom.R"), chdir = TRUE)

test_that("the grid has 126 main models, fixed unique seeds and published names", {
  g <- make_model_grid()
  expect_equal(nrow(g), 126)
  expect_true("4class_cubic_nre_drsc_model" %in% g$model_name)
  g_all <- make_model_grid(variants = names(lcmm_variants))
  expect_equal(nrow(g_all), 126 * 3 + 63)
  expect_false(anyDuplicated(g_all$seed) > 0)
  expect_equal(g_all$seed[g_all$model_name == "4class_cubic_nre_drsc_model"],
               g$seed[g$model_name == "4class_cubic_nre_drsc_model"])
  expect_true(all(g_all$outcome[g_all$variant == "reporting"] == "drsc_reporting"))
})

test_that("check_class_keys stops when a class id is not a comuna code of its data", {
  d <- data.frame(id_comuna = c("05101", "05101", "13101", "13101"), ano = c(2011, 2012, 2011, 2012),
                  drsc = c(0.2, 0.3, 0.4, 0.5))
  d$id <- as.integer(d$id_comuna)
  fit <- function(ids) list(list(model_name = "m", data = "main",
                                 model = list(ng = 1, call = list(fixed = drsc ~ year),
                                              pprob = data.frame(id = ids, class = 1))))
  expect_equal(check_class_keys(fit(c(5101L, 13101L)), d)$unknown, 0)
  expect_error(check_class_keys(fit(c(1L, 2L)), d), "do not match")
  d_bad <- d; d_bad$id <- seq_len(nrow(d))
  expect_error(check_class_keys(fit(c(5101L, 13101L)), d_bad))
})

test_that("clustered multinomial SEs equal sandwich::vcovCL for two classes", {
  skip_if_not_installed("sandwich")
  set.seed(1)
  n <- 300
  d <- data.frame(x = rnorm(n), z = factor(sample(c("a", "b"), n, TRUE)), g = sample(1:20, n, TRUE))
  d$y <- factor(rbinom(n, 1, plogis(0.5 * d$x)))
  f  <- nnet::multinom(y ~ x + z, data = d, trace = FALSE)
  gl <- stats::glm(y ~ x + z, data = d, family = stats::binomial)
  expect_equal(sqrt(diag(multinom_cluster_vcov(f, d, "g"))),
               sqrt(diag(sandwich::vcovCL(gl, cluster = ~g, type = "HC1"))), tolerance = 1e-3)
})
