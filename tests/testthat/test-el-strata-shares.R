test_that("stratum shares are not taken from respondents only", {
  skip_if_not_installed("survey")
  set.seed(1)
  n <- 900
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), st = factor(sample(1:3, n, TRUE)), w = 1)
  y <- 1 + 0.5 * d$x1 + 0.8 * d$x2 + 0.5 * as.numeric(d$st) + rnorm(n, 0, 0.8)
  r <- runif(n) < plogis(1.5 - 0.5 * y)
  d$y <- ifelse(r, y, NA)
  mu <- colMeans(d[c("x1", "x2")])
  design <- function(data) survey::svydesign(ids = ~1, strata = ~st, weights = ~w, data = data)
  f <- function(formula, data, mu, ...) {
    nmar(formula, design(data), el_engine(variance_method = "none", auxiliary_means = mu, ...))
  }

  expect_warning(a <- f(y ~ x1 + x2 | x1, d[r, ], mu, n_total = n), "respondents-only")
  none <- expect_no_warning(f(y ~ x1 + x2 | x1, d[r, ], mu, n_total = n, strata_augmentation = FALSE))
  expect_equal(a$y_hat, none$y_hat, tolerance = 1e-8)
  expect_lt(abs(a$y_hat - mean(y)), 0.12)

# Known shares in the formula give the estimate of the full sample, without a warning
  share <- prop.table(table(d$st))
  mu_st <- c(mu, st2 = share[["2"]], st3 = share[["3"]])
  known <- expect_no_warning(f(y ~ x1 + x2 + st | x1, d[r, ], mu_st, n_total = n))
  expect_equal(known$y_hat, f(y ~ x1 + x2 | x1, d, mu)$y_hat, tolerance = 1e-6)
})

test_that("stratum shares are shares of the total weight", {
  st <- factor(c("a", "a", "b", "c"))
  aug <- NMAR:::el_augment_strata_aux(cbind(x = c(1, 3, 2, 5)), st, c(1, 2, 3, 4), c(x = 0))
  expect_equal(aug$means, c(x = 0, strata_b = 0.3, strata_c = 0.4))
})
