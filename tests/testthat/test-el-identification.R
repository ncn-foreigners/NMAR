gen_el <- function(n, seed) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + 0.5 * x1 + 0.8 * x2 + rnorm(n, 0, 0.8)
  data.frame(y = ifelse(runif(n) < plogis(0.9 - 0.5 * y), y, NA), x1, x2, x1b = 2 * x1)
}
el_none <- function(...) el_engine(variance_method = "none", ...)

test_that("models with too few constraints are reported (E1)", {
  d <- gen_el(600, 3)
  expect_warning(a <- nmar(y ~ x1 | x1, d, el_none()), "3 response parameters, but only 2 constraints")
  expect_false(a$diagnostics$identified)
  expect_warning(nmar(y ~ 1, d, el_none()), "not identified")
# Collinear auxiliaries count once
  expect_warning(b <- nmar(y ~ x1 + x1b | x1, d, el_none()), "only 2 constraints")
  expect_true(is.na(b$y_hat))
})

test_that("too few constraints and impossible means are told apart (E1)", {
# A mean outside the range of the data has no solution.
  old <- options(nmar.el_aux_z_threshold = 1e6)
  on.exit(options(old))
  d <- gen_el(600, 3)
  far <- c(x1 = 50)
  expect_warning(a <- nmar(y ~ x1 | x1, d, el_none(auxiliary_means = far)), "only 2 constraints")
  expect_false(a$converged)
  expect_false(a$diagnostics$identified)
  expect_warning(
    expect_error(nmar(y ~ x1 | x1, d, el_none(auxiliary_means = far, on_failure = "error")), "only 2 constraints"),
    NA
  )
  expect_warning(b <- nmar(y ~ x1 + x2 | x1, d, el_none(auxiliary_means = c(far, x2 = 50))),
                 "No empirical likelihood estimate")
  expect_false(b$converged)
  expect_null(b$diagnostics$identified)
})

test_that("identified models give no warning, whatever the units (E1)", {
  d <- gen_el(600, 3)
  expect_no_warning(a <- nmar(y ~ x1 + x2 | x1, d, el_none()))
  expect_true(a$diagnostics$identified)
  expect_no_warning(nmar(y ~ x1, d, el_none()))
  d$x1 <- 1e4 * d$x1
  d$x2 <- 1e5 * d$x2
  expect_no_warning(b <- nmar(y ~ x1 + x2 | x1, d, el_none(standardize = FALSE)))
  expect_equal(b$y_hat, a$y_hat, tolerance = 1e-5)
})
