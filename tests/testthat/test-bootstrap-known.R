boot <- function(...) NMAR:::bootstrap_variance(...)
wmean <- function(data, ...) list(y_hat = mean(data$y), converged = TRUE)

test_that("the bootstrap reproduces the standard error of a mean", {
  set.seed(5)
  d <- data.frame(y = rnorm(100))
  b <- boot(d, wmean, mean(d$y), bootstrap_reps = 2000)
  expect_equal(b$se, sd(d$y) * sqrt(99 / 100) / 10, tolerance = 0.06)
  expect_equal(b$variance, var(b$replicates))
})

test_that("failing replicates are counted, reported and never hidden", {
  d <- data.frame(y = rnorm(20))
  k <- 0
  some <- function(data, ...) { k <<- k + 1; if (k %% 2) stop("no") else wmean(data) }
  expect_warning(b <- boot(d, some, 0, bootstrap_reps = 20), "10 out of 20")
  expect_equal(sum(is.na(b$replicates)), 10L)
  expect_error(boot(d, function(data, ...) stop("no"), 0, bootstrap_reps = 4), "All bootstrap replicates failed")
  expect_error(boot(d, function(data, ...) list(y_hat = 1, converged = FALSE), 0, bootstrap_reps = 4), "failed")
  k <- 0
  once <- function(data, ...) { k <<- k + 1; if (k == 1) wmean(data) else list(y_hat = NaN, converged = TRUE) }
  expect_error(suppressWarnings(boot(d, once, 0, bootstrap_reps = 4)), "Too few successful")
  expect_error(boot(d, wmean, 0, bootstrap_reps = 1), "at least 2")
  expect_error(boot(d[0, , drop = FALSE], wmean, 0, bootstrap_reps = 5), "empty")
  expect_error(boot(1:3, wmean, 0, bootstrap_reps = 5), "Unsupported")
})

test_that("resamples that the guard refuses are drawn again", {
  d <- data.frame(y = c(rep(0, 6), 1))
  has_one <- function(indices, data) any(data$y[indices] == 1)
  set.seed(1)
  b <- boot(d, wmean, 0, bootstrap_reps = 60, resample_guard = has_one)
  expect_gt(min(b$replicates), 0)
  expect_error(boot(d, wmean, 0, bootstrap_reps = 3, resample_guard = function(...) FALSE), "All bootstrap")
})

test_that("designs: known standard error, and refusals", {
  skip_if_not_installed("survey")
  skip_if_not_installed("svrep")
  set.seed(3)
  d <- data.frame(y = rnorm(120), g = rep(1:3, 40), w = 2)
  D <- survey::svydesign(ids = ~1, weights = ~w, data = d)
  m <- function(data, ...) list(y_hat = weighted.mean(data$variables$y, weights(data)), converged = TRUE)
  b <- boot(D, m, mean(d$y), bootstrap_reps = 1000)
  expect_equal(b$se, as.numeric(survey::SE(survey::svymean(~y, D))), tolerance = 0.08)
  expect_error(boot(D, m, 0, bootstrap_reps = 1), "at least 2")
  expect_error(boot(D[0, ], m, 0, bootstrap_reps = 5), "empty")
  expect_error(boot(D, m, 0, bootstrap_reps = 5, bootstrap_settings = 1), "must be a list")
  expect_error(boot(D, m, 0, bootstrap_reps = 5, bootstrap_options = 1), "must be a list")
  expect_error(boot(D, m, 0, bootstrap_reps = 5, bootstrap_settings = list(replicates = 9)), "must not include")
  expect_error(boot(D, m, NA_real_, bootstrap_reps = 5, bootstrap_mse = TRUE), "point_estimate")
  P <- survey::postStratify(D, ~g, data.frame(g = 1:3, Freq = c(100, 80, 60)))
  expect_error(boot(P, m, 0, bootstrap_reps = 5), "post-stratification")
})

test_that("designs with a finite population correction or PPS are flagged", {
  skip_if_not_installed("survey")
  d <- data.frame(y = 1:10, N = 100, p = 0.1)
  info <- NMAR:::nmar_detect_survey_design_assumptions
  expect_equal(info(d)$risk_labels, character())
  expect_false(NMAR:::nmar_warn_survey_bootstrap_assumptions(d))
  W <- survey::svydesign(ids = ~1, weights = ~N, data = d)
  expect_false(info(W)$has_probability_risk)
  F <- survey::svydesign(ids = ~1, fpc = ~N, data = d)
  expect_true("FPC" %in% info(F)$risk_labels)
  expect_true("explicit probs= argument" %in% info(survey::svydesign(ids = ~1, probs = ~p, data = d))$risk_labels)
  B <- survey::svydesign(ids = ~1, fpc = ~p, pps = "brewer", data = d)
  expect_true("explicit pps= argument" %in% info(B)$risk_labels)
  expect_warning(NMAR:::nmar_warn_survey_bootstrap_assumptions(F), "FPC")
})

test_that("the backend option is checked, and future gives usable replicates", {
  d <- data.frame(y = rnorm(50))
  old <- options(nmar.bootstrap_apply = "cluster")
  on.exit(options(old))
  expect_error(boot(d, wmean, 0, bootstrap_reps = 5), "must be one of")
  options(nmar.bootstrap_apply = NA)
  expect_error(boot(d, wmean, 0, bootstrap_reps = 5), "must be one of")
  skip_if_not_installed("future.apply")
  options(nmar.bootstrap_apply = "future")
  set.seed(9)
  a <- boot(d, wmean, 0, bootstrap_reps = 6)
  set.seed(9)
  b <- boot(d, wmean, 0, bootstrap_reps = 6)
  expect_equal(a$replicates, b$replicates)
  expect_length(unique(a$replicates), 6L)
  ap <- NMAR:::nmar_bootstrap_apply
  expect_equal(ap(1:3, function(i) i^2, use_progress = FALSE), list(1, 4, 9))
})
