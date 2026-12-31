test_that("all methods offer the same densities as exptilt_engine()", {
  k <- eval(formals(exptilt_engine)$y_dens)
  expect_identical(k, c("normal", "lognormal", "exponential", "binomial"))
  expect_identical(k, names(et_density_families()))
  for (m in list(exptilt.data.frame, exptilt.survey.design)) expect_identical(eval(formals(m)$y_dens), k)
  expect_error(exptilt_engine(y_dens = "auto"), "normal")
})
