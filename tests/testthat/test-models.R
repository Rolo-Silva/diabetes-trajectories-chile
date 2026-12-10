# Tests of the model grid, the class-key check and the clustered multinomial
# standard errors. Run from the repository root: testthat::test_dir("tests/testthat")

source(file.path("..", "..", "R", "08_lcmm_grid.R"), chdir = TRUE)
source(file.path("..", "..", "R", "05_multinom.R"), chdir = TRUE)
source(file.path("..", "..", "R", "09_glmm.R"), chdir = TRUE)
source(file.path("..", "..", "R", "10_replication.R"), chdir = TRUE)
source(file.path("..", "..", "R", "11_three_step.R"), chdir = TRUE)

test_that("the grid has 126 main models, fixed unique seeds and published names", {
  g <- make_model_grid(variants = "main")
  expect_equal(nrow(g), 126)
  expect_true("4class_cubic_nre_drsc_model" %in% g$model_name)
  g_all <- make_model_grid(variants = names(lcmm_variants))
  expect_equal(nrow(g_all), 126 * 4 + 63)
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

test_that("every GLMM sensitivity specification has a branch per relevant outcome", {
  g <- glmm_spec_grid()
  expect_equal(nrow(g), 16)
  expect_false(anyDuplicated(g$name) > 0)
  expect_true(all(g$outcome[g$spec == "dgcc_2017_2023"] == "dgcc"))
})

test_that("distance to 80% uses pooled counts and floors the gap at zero", {
  p <- data.frame(ano = 2020, drsc_reporting_num = c(90, 40), drsc_reporting_den = c(100, 100),
                  drsc_num = c(90, 40), drsc_den = c(100, 100), dgcc_num = c(50, 50), dgcc_den = c(100, 100))
  g <- make_coverage_gap_80(p)
  r <- g[g$outcome == "drsc", ]
  expect_equal(r$national_pct, 65)
  expect_equal(r$pct_comunas_at_target, 50)
  expect_equal(r$mean_gap_points, 20)
})

test_that("class agreement is label-invariant", {
  a <- c(1, 1, 2, 2, 3, 3)
  expect_equal(best_class_agreement(a, c(3, 3, 1, 1, 2, 2)), 1)
  expect_equal(adjusted_rand_index(a, c(3, 3, 1, 1, 2, 2)), 1)
})

test_that("the ML three-step solves its score equations", {
  set.seed(3)
  n <- 200
  x <- rnorm(n)
  cl <- 1 + (x + rnorm(n) > 0.5)
  post <- cbind(ifelse(cl == 1, 0.9, 0.1), ifelse(cl == 2, 0.9, 0.1))
  X <- cbind("(Intercept)" = 1, x = x)
  r <- ml3step(post, X, ref = 1, cluster = sample(1:15, n, TRUE))
  expect_lt(r$max_abs_score_sum[1], 1e-3)
  expect_gt(r$estimate[r$term == "x"], 0)
})

test_that("an exported fit is imported unchanged and a wrong seed stops the import", {
  g <- make_model_grid(variants = "main")[1, ]
  fit <- list(model_name = g$model_name, seed = g$seed, model = list(ng = 1), error = NA)
  dir <- tempfile()
  export_lcmm_fit(fit, dir)
  expect_identical(import_lcmm_task(g, dir), fit)
  g2 <- g; g2$seed <- g$seed + 1L
  expect_error(import_lcmm_task(g2, dir))
})

test_that("tiers cover every variant once and the stability grid has 1,120 fits", {
  expect_setequal(unlist(lcmm_tiers), names(lcmm_variants))
  source(file.path("..", "..", "R", "12_resampling.R"), chdir = TRUE)
  r <- make_resampling_grid()
  expect_equal(nrow(r), 7 * 20 * 2 * 2 * 2)
  expect_true(all(r$reference %in% make_model_grid(variants = c("main", "covid"))$model_name))
})
