gen_il <- function(n, seed) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + 0.5 * x1 + 0.4 * x2 + rnorm(n)
  r <- runif(n) < plogis(0.9 + 0.3 * x1 - 0.7 * y)
  data.frame(y = ifelse(r, y, NA), x1, x2)
}
il_none <- function(...) induced_logit_engine(variance_method = "none", ...)

test_that("response covariance is the sandwich of the stacked equations (I1)", {
  skip_if_not_installed("numDeriv")
  d <- gen_il(700, 1)
  f <- nmar(y ~ x1 + x2 | x1, d, il_none())
  r <- !is.na(d$y)
  X <- cbind(1, d$x1, d$x2)
  y0 <- ifelse(r, d$y, 0)
  psi <- function(t) {
    mu <- drop(X %*% t[1:3])
    Z <- cbind(1, d$x1, mu)
    cbind(r * (y0 - mu) * X, (r - plogis(drop(Z %*% t[4:6]))) * Z)
  }
  t0 <- c(coef(lm(y ~ x1 + x2, d)), coef(f))
  expect_lt(max(abs(colSums(psi(t0)))), 1e-4)
  J <- numDeriv::jacobian(function(t) colSums(psi(t)), t0)
  V <- solve(J) %*% crossprod(psi(t0)) %*% t(solve(J))
  expect_equal(unname(f$model$vcov), unname(V[4:6, 4:6]), tolerance = 1e-5)
})

test_that("the stacked covariance is invariant to units and to standardize (I1)", {
  d <- gen_il(700, 2)
  a <- nmar(y ~ x1 + x2 | x1, d, il_none())$model$vcov
  expect_equal(nmar(y ~ x1 + x2 | x1, d, il_none(standardize = TRUE))$model$vcov, a, tolerance = 1e-6)
  d$x1 <- 1e4 * d$x1
  b <- nmar(y ~ x1 + x2 | x1, d, il_none(standardize = TRUE))$model$vcov
  expect_equal(b[2, 2] * 1e8, a[2, 2], tolerance = 1e-5)
})

test_that("survey covariance agrees with the iid one and reflects clusters (I1)", {
  skip_if_not_installed("survey")
  d <- gen_il(700, 3)
  a <- nmar(y ~ x1 + x2 | x1, d, il_none())$model$vcov
  des <- survey::svydesign(ids = ~1, weights = ~1, data = d)
  b <- nmar(y ~ x1 + x2 | x1, des, il_none())$model$vcov
  expect_equal(b, a * 700 / 699, tolerance = 1e-5, ignore_attr = TRUE)
# Every row three times in one cluster: same information as the original rows
  d3 <- d[rep(seq_len(700), each = 3), ]
  d3$id <- rep(seq_len(700), each = 3)
  des3 <- survey::svydesign(ids = ~id, weights = ~1, data = d3)
  v <- nmar(y ~ x1 + x2 | x1, des3, il_none())$model$vcov
  expect_equal(v, b, tolerance = 1e-5, ignore_attr = TRUE)
})
