# Means of a shifted outcome move with it, whatever the population size given is.
# Standard errors must not depend on the origin of the outcome when N is the sum of
# the weights: the estimates then move with the outcome.
origin_data <- function(shift = 0) {
  set.seed(1)
  n <- 800
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  y <- 1 + d$x1 + d$x2 + rnorm(n)
  d$w <- runif(n, 1, 5)
  r <- runif(n) < plogis(.6 + .3 * d$x1 - .5 * y)
  d$y <- ifelse(r, y + shift, NA)
  d
}

test_that("standard errors with totals of the sample ignore the origin of y", {
  f <- function(shift, ...) suppressMessages(NMAR:::ps_nmar(y ~ x1 + x2, ~x1,
    origin_data(shift), "sample", weights = "w", imputation = "mean", ...))
  k <- c("Y1", "Y2", "Y3")
  for (a in list(list(), list(method = "chang_kott"), list(sampling = "poisson"))) {
    p <- do.call(f, c(0, a))
    q <- do.call(f, c(1000, a))
    expect_equal(q$estimates[k], p$estimates[k] + 1000, tolerance = 1e-7)
    expect_equal(q$se[1:3], p$se[1:3], tolerance = 1e-4)
  }
})

test_that("imputation means are Hajek means: N may differ from the sum of the weights", {
  d <- origin_data()
  s <- colSums(d$w * cbind("(Intercept)" = 1, d[c("x1", "x2")]))
  f <- function(shift, k, ...) suppressWarnings(suppressMessages(NMAR:::ps_nmar(
    y ~ x1 + x2, ~x1, origin_data(shift), k * s, weights = "w", imputation = "mean",
    ...)))
  for (k in c(1, 1.03)) for (a in list(list(), list(model = "respondents",
                                                    method = "chang_kott"))) {
    p <- do.call(f, c(0, k, a))
    q <- do.call(f, c(1000, k, a))
    y <- c("Y2", "Y3")
    expect_equal(q$estimates[y], p$estimates[y] + 1000, tolerance = 1e-7)
    expect_equal(q$se[2:3], p$se[2:3], tolerance = 1e-4)
    # known value: weighted mean of observed and imputed values
    i <- is.na(d$y)
    m <- NMAR:::.mom_Rc(unname(p$xi), p$d, p$nr$X, p$nr$V)$m0
    expect_equal(p$estimates[["Y2"]],
                 (sum((d$w * d$y)[!i]) + sum(d$w[i] * m)) / sum(d$w))
  }
})

test_that("the given population size and the sum of the weights are both reported", {
  d <- origin_data()
  s <- colSums(d$w * cbind("(Intercept)" = 1, d[c("x1", "x2")]))
  f <- function(k, w = "w") NMAR:::ps_nmar(y ~ x1 + x2, ~x1, d, k * s, weights = w,
                                           imputation = "mean")
  p <- suppressMessages(f(1.03))
  expect_equal(p$N, 1.03 * sum(d$w), ignore_attr = TRUE)
  expect_equal(p$N_hat, sum(d$w))
  expect_output(print(p), "sum of weights")
  expect_output(print(summary(p)), "sum of weights")
  # p then contains the sampling fraction, so that the imputed values are wrong
  expect_warning(suppressMessages(f(1, NULL)), "add up to 800")
})
