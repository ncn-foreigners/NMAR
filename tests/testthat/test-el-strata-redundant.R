strata_data <- function(n = 600, seed = 3) {
  set.seed(seed)
  st <- factor(sample(1:4, n, TRUE))
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + 0.5 * x1 + 0.8 * x2 + 0.3 * as.numeric(st) + rnorm(n, 0, 0.8)
  data.frame(y = ifelse(runif(n) < plogis(1.2 - 0.5 * y), y, NA), x1, x2, st, w = 1 + as.numeric(st) / 4)
}

test_that("a stratum in the formula and in the design is used once (E3)", {
  skip_if_not_installed("survey")
  d <- strata_data()
  des <- survey::svydesign(ids = ~1, strata = ~st, weights = ~w, data = d)
  f <- function(formula, ...) nmar(formula, des, el_engine(variance_method = "none", ...))
  auto <- f(y ~ x1 + x2 | x1 + st)
  expect_no_warning(both <- f(y ~ x1 + x2 + st | x1 + st))
  expect_true(is.finite(both$y_hat))
  expect_equal(both$y_hat, auto$y_hat, tolerance = 1e-8)
# Known means may be given for the stratum as well
  mm <- model.matrix(~ x1 + x2 + st, d)[, -1]
  mu <- colSums(mm * d$w) / sum(d$w)
  expect_equal(f(y ~ x1 + x2 + st | x1 + st, auxiliary_means = mu)$y_hat, auto$y_hat, tolerance = 1e-8)
# Only the dummies in the span are left out
  aug <- NMAR:::el_augment_strata_aux(cbind(s2 = as.numeric(d$st == 2)), d$st, d$w, sum(d$w), NULL)
  expect_equal(colnames(aug$mat), c("s2", "strata_3", "strata_4"))
})
