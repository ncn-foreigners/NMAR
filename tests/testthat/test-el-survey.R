test_that("EL survey path produces finite SE and df when survey available", {
  skip_if_not_installed("survey")
  set.seed(456)
  N <- 400
  x <- stats::rchisq(N, df = 2)
  eps <- stats::rnorm(N)
  y <- x + eps * sqrt(x) / 5
  pr <- stats::plogis(0.2 * y - (-1.5))
  r <- stats::rbinom(N, 1, pr)
  df <- data.frame(y_miss = ifelse(r == 1, y, NA_real_), x = x)
  design <- survey::svydesign(ids = ~1, weights = ~1, data = df)

  eng <- make_engine(
    auxiliary_means = c(x = mean(df$x)),
    variance_method = "linearization",
    standardize = TRUE,
    control = list(maxit = 200)
  )
  fit <- nmar(y_miss ~ x, data = design, engine = eng)
  expect_true(isTRUE(fit$converged))
  se <- nmar_result_get_se(fit)
  expect_true(is.finite(se))
  inf <- nmar_result_get_inference(fit)
  expect_equal(inf$df, 399)
  diag <- fit$diagnostics
  expect_lt(diag$max_equation_residual, 1e-6)
})
