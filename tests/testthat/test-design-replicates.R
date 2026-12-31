test_that("two-stage designs: linearization agrees with replicates", {
  skip_on_cran()
  skip_if_not_installed("survey")
  skip_if_not_installed("svrep")
  d <- hand_data(1200, 2)
  d$psu <- rep(1:60, each = 20)
  d$ssu <- rep(1:20, 60)
  d$N1 <- 300
  d$N2 <- 40
  d$ww <- 10
  des <- list(
    both = survey::svydesign(ids = ~ psu + ssu, fpc = ~ N1 + N2, data = d),
    first = suppressWarnings(survey::svydesign(ids = ~ psu + ssu, fpc = ~N1, weights = ~ww, data = d))
  )
  for (k in names(des)) {
    f <- nmar(y ~ x + z | x, des[[k]], method = method_calib())
    r <- nmar_replicate(f, seed = 1, B = 100)
    expect_equal(r$se[["mean"]], se(f), tolerance = 0.15, info = k)
  }
})

test_that("nmar_select() with a finite population correction", {
  skip_if_not_installed("survey")
  d <- hand_data(700)
  d$one <- 1
  d$huge <- 1e9
  d$half <- 2 * nrow(d)
  p <- lapply(list(none = NULL, huge = ~huge, half = ~half), function(fpc) {
    s <- if (is.null(fpc)) survey::svydesign(ids = ~1, weights = ~one, data = d) else
      survey::svydesign(ids = ~1, fpc = fpc, data = d)
    f <- nmar(y ~ x + z | x, s, method = method_exptilt())
    list(se = se(f), tests = nmar_select(f, ~ y + x + g, ~x)$tests)
  })
  # a tiny sampling fraction is no correction
  expect_equal(p$huge$tests$LR, p$none$tests$LR, tolerance = 1e-5)
  expect_equal(p$huge$tests$scale, p$none$tests$scale, tolerance = 1e-5)
  expect_lt(p$half$se, 0.9 * p$none$se)
  expect_false(isTRUE(all.equal(p$half$tests$scale, p$none$tests$scale, tolerance = 1e-4)))
})
