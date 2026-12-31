test_that("nmar_boot() without the covariates of nonrespondents", {
  d <- hand_data(600)
  m <- d
  m[is.na(m$y), c("x", "z")] <- NA
  e <- selection_engine("calibration", totals = c("(Intercept)" = nrow(d), x = sum(d$x), z = sum(d$z)))
  a <- nmar(y ~ x + z | x, d, engine = e)
  b <- nmar(y ~ x + z | x, m, engine = e)
  expect_equal(mean_se(b), mean_se(a), tolerance = 1e-8)
  s <- vapply(list(a, b), function(f) nmar_boot(f, B = 60, type = "unconditional", seed = 1)$se, 0)
  expect_equal(s[2], s[1], tolerance = 0.3)
})
