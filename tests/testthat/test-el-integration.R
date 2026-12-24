set.seed(2025)

test_that("EL engine runs and returns expected structure (data.frame)", {
  dat <- make_iid_nmar(n = 400, alpha = 0.4, seed = 2025)
  eng <- make_engine(variance_method = "none", auxiliary_means = c(X = 0))
  expect_warning(res <- nmar(formula = Y_miss ~ X, data = dat, engine = eng), "2 solutions")

  expect_s3_class(res, "nmar_result_el")
  expect_true(res$converged)
  expect_true(is.numeric(res[['y_hat']]))
  expect_true(is.numeric(res[['se']]))

  est <- res[['y_hat']]
  expect_equal(as.numeric(est), res[['y_hat']])

  ci <- confint(res)
  expect_true(is.matrix(ci) && nrow(ci) == 1)
  expect_equal(rownames(ci), "Y_miss")

  w <- weights(res)
  expect_length(w, sum(!is.na(dat$Y_miss)))
  expect_equal(sum(w), 1)
})
