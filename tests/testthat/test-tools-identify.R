skip_on_cran()
skip_if_not_installed("survey")

d <- tools_data()
des <- tools_design(d)
f <- f_tools
engines <- tools_engines()
fits <- tools_fits(d)
ps <- function(...) tools_ps(d, ...)

test_that("nmar_diagnostics() has the first stage and the test of the totals", {
  r <- ps(model = "respondents", method = "chang_kott")
  o <- nmar_diagnostics(fits$calib)
  e <- nmar_diagnostics(r)
  expect_equal(o$first_stage$F, e$first_stage$F, tolerance = 1e-6)
  expect_equal(o$J$J, fits$calib$diagnostics$test$J, tolerance = 1e-6)
  expect_equal(o$weights, e$weights, tolerance = 1e-6)
  expect_output(print(o), "First-stage F")
  t <- nmar_diagnostics(fits$riddles)
  m <- nmar_diagnostics(ps(model = "respondents", method = "mip"))
  expect_equal(t$first_stage$F, m$first_stage$F, tolerance = 1e-6)
  expect_false(any(grepl("Over-identification", capture.output(print(t)))))
  expect_equal(nmar_diagnostics(fits$el)$weights[["n_eff"]],
               1 / sum(weights(fits$el)^2), tolerance = 1e-8)
  # a covariate of the response model without a total: F has no meaning
  x <- quiet(nmar(ly ~ age + earners | hhsize, d, el_engine(variance_method = "none")))
  expect_true(is.na(nmar_diagnostics(x)$first_stage$F))
  expect_output(print(nmar_diagnostics(x)), "without a total")
})

test_that("nmar_weak_ci() gives the sets of ps_nmar() and works without a solution", {
  r <- nmar_weak_ci(ps(model = "respondents", method = "chang_kott"))
  for (n in c("calib", "regression", "el")) {
    o <- nmar_weak_ci(fits[[n]])
    expect_equal(o$mean, r$mean, tolerance = 1e-5, label = n)
    expect_equal(o$gamma_y, r$gamma_y, tolerance = 1e-5, label = n)
    expect_equal(o$estimate[["mean"]], fits[[n]]$y_hat, tolerance = 1e-8)
    expect_equal(unname(o$wald["mean", ]), unname(drop(confint(fits[[n]]))), tolerance = 1e-6)
  }
  t <- nmar_weak_ci(fits$riddles)
  expect_equal(t$mean, nmar_weak_ci(ps(model = "respondents", method = "mip"))$mean, tolerance = 1e-5)
  expect_equal(t$estimate[["mean"]], fits$riddles$y_hat)
  expect_equal(nmar_weak_ci(fits$tilt)$mean, t$mean, tolerance = 1e-5)
  sh <- nmar_weak_ci(fits$calib, assume = "shadow")
  expect_equal(sh$mean, nmar_weak_ci(ps(model = "respondents", method = "chang_kott"),
                              assume = "shadow")$mean, tolerance = 1e-6)
  expect_output(print(sh), "nmar\\(\\)")
  # survey design: t instead of normal quantiles
  x <- quiet(nmar(f, des, calib_engine()))
  expect_equal(unname(nmar_weak_ci(x)$wald["mean", ]), unname(drop(confint(x))), tolerance = 1e-6)
  for (e in list(calib_engine(control = list(maxit = 1)),
                 tilt_engine(control = list(maxit = 1)),
                 el_engine(variance_method = "none", control = list(maxit = 1)))) {
    x <- quiet(nmar(f, d, e))
    expect_true(is.na(x$y_hat))
    o <- nmar_weak_ci(x)
    expect_true(is.na(o$estimate[["mean"]]))
    expect_true(all(is.finite(o$mean)))
    expect_error(nmar_diagnostics(x), "did not converge")
  }
})

test_that("tools without a meaning for an engine say so", {
  expect_error(nmar_weak_ci(1), "result of nmar")
  expect_error(nmar_gof(fits$calib), "tilt_engine")
  expect_error(nmar_impute(fits$el), "outcome model")
  expect_error(predict(fits$calib), "outcome model")
  expect_error(residuals(fits$el), "outcome model")
  old <- quiet(nmar(ly ~ gender + age + hhsize + distB | gender + hhsize + distB, d,
                    exptilt_engine(variance_method = "none")))
  expect_error(nmar_weak_ci(old), "calib_engine")
  cat <- quiet(nmar(factor(ly > 7.5) ~ gender + distB | gender, d, categorical_engine()))
  expect_error(nmar_diagnostics(cat), "calib_engine")
  x <- quiet(nmar(ly ~ age + earners | hhsize, d, el_engine(variance_method = "none")))
  expect_error(nmar_weak_ci(x), "totals of all response-model covariates")
  x <- quiet(nmar(f, d, el_engine(variance_method = "none", trim_cap = 2.6)))
  expect_warning(nmar_diagnostics(x), "trimmed")
})
