test_that("EL runs with a custom family lacking second derivatives", {
  df <- make_iid_nmar(n = 250, alpha = 0.6, seed = 4401)

  custom_logit <- list(
    name = "logit",
    linkinv = stats::plogis,
    mu.eta = function(eta) {
      p <- stats::plogis(eta)
      p * (1 - p)
    },
    score_eta = function(eta, y) {
      p <- stats::plogis(eta)
      ifelse(y == 1, 1 - p, -p)
    }
  )

  eng <- el_engine(
    auxiliary_means = c(X = 0),
    variance_method = "none",
    standardize = TRUE,
    family = custom_logit
  )

  fit <- nmar(Y_miss ~ X, data = df, engine = eng, trace_level = 0)
  expect_s3_class(fit, "nmar_result_el")
  expect_true(isTRUE(fit$converged))
  expect_equal(fit$y_hat, nmar(Y_miss ~ X, data = df, engine = el_engine(
    auxiliary_means = c(X = 0), variance_method = "none"))$y_hat, tolerance = 1e-6)
# a link that is not built in: complementary log-log
  cll <- list(name = "cloglog", linkinv = function(eta) -expm1(-exp(eta)),
              mu.eta = function(eta) exp(eta - exp(eta)),
              score_eta = function(eta, y) exp(eta - exp(eta)) / -expm1(-exp(eta)))
  b <- nmar(Y_miss ~ X, data = df, engine = el_engine(auxiliary_means = c(X = 0), family = cll))
  expect_true(b$converged)
  expect_true(is.finite(b$se))
  p <- cll$linkinv(coef(b)[1] + coef(b)[2] * df$Y_miss[!is.na(df$Y_miss)])
  expect_equal(as.numeric(weights(b, scale = "population")), unname(1 / p), tolerance = 1e-6)
})
