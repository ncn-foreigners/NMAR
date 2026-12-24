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
  expect_warning(b <- nmar(y ~ x1 | x1, d, el_none(start = list(beta = c("(Intercept)" = -1, y = 1, x1 = 0.5)))), "not identified")
# Why it matters: the estimate depends on the starting value
  expect_gt(abs(a$y_hat - b$y_hat), 0.1)
  expect_warning(nmar(y ~ 1, d, el_none()), "not identified")
# Collinear auxiliaries count once
  Xc <- as.matrix(d[c("x1", "x1b")])
  chk <- NMAR:::el_check_identification(diag(3), Xc, K_beta = 3)
  expect_match(chk$problem, "only 2 constraints")
  expect_null(NMAR:::el_check_identification(diag(3), as.matrix(d[c("x1", "x2")]), K_beta = 3)$problem)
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
