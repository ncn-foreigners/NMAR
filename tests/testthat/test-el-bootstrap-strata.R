test_that("bootstrap replicates use the settings of the user (E2)", {
  skip_if_not_installed("survey")
  set.seed(3)
  n <- 400
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), st = factor(sample(1:4, n, TRUE)), w = runif(n, 1, 3))
  d$y <- 1 + 0.5 * d$x1 + 0.8 * d$x2 + rnorm(n, 0, 0.8)
  d$y[runif(n) > plogis(0.9 - 0.5 * d$y)] <- NA
  des <- survey::svydesign(ids = ~1, strata = ~st, weights = ~w, data = d)

  seen <- NULL
  local_mocked_bindings(
    bootstrap_variance = function(data, estimator_func, point_estimate, ...) {
      seen <<- list(data = data, f = estimator_func, args = list(...))
      list(se = 1)
    },
    .package = "NMAR"
  )
  for (aug in c(TRUE, FALSE)) {
    for (mu in list(NULL, c(x1 = 0, x2 = 0))) {
      fit <- nmar(y ~ x1 + x2 | x1, des, el_engine(strata_augmentation = aug, auxiliary_means = mu))
      expect_identical(seen$args$engine_args$strata_augmentation, aug)
      expect_identical(seen$args$engine_args$auxiliary_means, mu)
# A replicate with the original weights must reproduce the estimate
      again <- expect_no_warning(seen$f(seen$data, seen$args$formula, seen$args$engine_args))
      expect_equal(again$y_hat, fit$y_hat, tolerance = 1e-8)
      expect_equal(anyDuplicated(names(again$diagnostics$auxiliary_means)), 0L)
    }
  }
})
