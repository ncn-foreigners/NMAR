test_that("a fit that did not converge is reported and returns NA (T3)", {
  d <- gen_tilt(400, 11)
  expect_warning(f <- fit_tilt(y ~ x2 | x1, d, control = list(maxit = 1)), "did not converge")
  expect_false(f$converged)
  expect_true(is.na(f$y_hat))
  expect_true(all(is.na(coef(f))))
  expect_length(f$diagnostics$last_iterate, 3)
  expect_output(print(f), "Converged: FALSE")
  expect_error(
    fit_tilt(y ~ x2 | x1, d, control = list(maxit = 1), on_failure = "error"),
    "did not converge"
  )
  ok <- expect_silent(fit_tilt(y ~ x2 | x1, d))
  expect_true(ok$converged)
  expect_lt(max(abs(ok$diagnostics$loss_value)), 1e-6)
})
