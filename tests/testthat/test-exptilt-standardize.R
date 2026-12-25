test_that("standardize never changes the estimate (T7)", {
  skip_on_cran() # slow
  d <- gen_tilt(500, 7)
  d$x1 <- 50 + 10 * d$x1
  d$yb <- ifelse(is.na(d$y), NA, as.numeric(d$y0 > 1))
  d$yp <- exp(d$y / 2)
  cases <- list(
    normal = y ~ x2 | x1, lognormal = yp ~ x2 | x1,
    exponential = yp ~ x2 | x1, binomial = yb ~ x2 | x1
  )
  for (dens in names(cases)) {
    a <- fit_tilt(cases[[dens]], d, y_dens = dens, standardize = FALSE)
    b <- fit_tilt(cases[[dens]], d, y_dens = dens, standardize = TRUE)
    expect_equal(b$y_hat, a$y_hat, tolerance = 1e-5, info = dens)
    expect_equal(coef(b), coef(a), tolerance = 1e-3, info = dens)
  }
})
