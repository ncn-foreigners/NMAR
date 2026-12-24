test_that("estimating equations solved to tight tolerance (max residual small)", {
  set.seed(3402)
  df <- make_iid_nmar(n = 300, alpha = 0.5, seed = 3402)
  fit <- el.data.frame(df, Y_miss ~ X,
    auxiliary_means = c(X = 0), standardize = TRUE,
    trim_cap = Inf, variance_method = "none"
  )
  expect_true(fit$converged)
  expect_lt(fit$diagnostics$max_equation_residual, 1e-6)
# the weights reproduce the population size and the mean of X
  w <- weights(fit, scale = "population")
  expect_equal(sum(w), 300)
  expect_equal(sum(w * df$X[!is.na(df$Y_miss)]), 0, tolerance = 1e-6)
})
