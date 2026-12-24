el_start_data <- function() {
  set.seed(1)
  d <- data.frame(X = rnorm(300))
  d$Y <- 2 + 0.5 * d$X + rnorm(300)
  d$Y[runif(300) > plogis(-0.6 + 0.4 * d$Y)] <- NA
  d
}

test_that("reasonable starting values, also without an intercept, give the same estimate", {
  d <- el_start_data()
  f <- function(...) suppressWarnings(nmar(Y ~ X, d, el_engine(  # has 2 solutions
    variance_method = "none", auxiliary_means = c(X = 0), ...)))$y_hat
  ref <- f()
  for (std in c(TRUE, FALSE)) {
    expect_equal(f(standardize = std, start = list(beta = c("(Intercept)" = -1, Y = 0.3), W = 0.4, lambda = c(X = 0.1))),
                 ref, tolerance = 1e-6)
    expect_equal(f(standardize = std, start = list(beta = c(Y = 0.5), z = 0.2)), ref, tolerance = 1e-6)
  }
  expect_error(f(start = list(beta = c(-1, 0.3))), "named")
})
