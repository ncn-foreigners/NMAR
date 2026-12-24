test_that("response_predictors can include non-auxiliary variables", {
  set.seed(4242)
  df <- make_iid_nmar(n = 350, alpha = 0.6, include_z = TRUE, seed = 4242)

# X and V are auxiliary, include Z as response-only predictor via |
  set.seed(1)
  df$V <- ifelse(is.na(df$Y_miss), 0, df$Y_miss - 2) + rnorm(nrow(df))
  res <- el.data.frame(
    data = df,
    formula = Y_miss ~ X + V | Z,
    auxiliary_means = NULL,
    standardize = FALSE,
    trim_cap = Inf,
    on_failure = "return",
    variance_method = "none"
  )

  expect_s3_class(res, "nmar_result_el")
  expect_true(isTRUE(res$converged))
  expect_true(is.numeric(res[['se']]))
  expect_true(is.na(res[['se']]) || res[['se']] >= 0)
# Coefficient vector should include Z as a response predictor
  expect_true(any(grepl("(^|\\b)Z(\\b|$)", names(res$model$coefficients))))
})
