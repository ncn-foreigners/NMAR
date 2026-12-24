test_that("MCAR sanity: EL is close to the mean of all units (large N)", {
  set.seed(7001)
  N <- 3000
  X <- rnorm(N)
  Y <- 1.5 + 0.6 * X + rnorm(N, sd = 0.3)
  p <- plogis(-0.5) # constant response probability, independent of Y
  R <- runif(N) < p
  df <- data.frame(Y_miss = Y, X = X)
  df$Y_miss[!R] <- NA_real_
  eng <- el_engine(variance_method = "none", standardize = FALSE)
  fit <- nmar(Y_miss ~ X, data = df, engine = eng)
  expect_true(fit$converged)
  expect_lt(abs(fit$y_hat - mean(Y)), 0.03)
})
