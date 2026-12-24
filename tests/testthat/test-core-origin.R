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
