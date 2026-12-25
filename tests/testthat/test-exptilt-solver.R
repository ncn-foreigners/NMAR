test_that("estimate does not depend on seed, weight scale or units (T4)", {
  skip_on_cran() # slow
  skip_if_not_installed("survey")
  d <- gen_tilt(800, 8)
  set.seed(9)
  d$w <- runif(800, 5, 15)
  d$w1 <- d$w / sum(d$w)
  eng <- exptilt_engine(variance_method = "none")
  f <- function(seed, w) {
    set.seed(seed)
    nmar(y ~ x2 | x1, survey::svydesign(ids = ~1, weights = w, data = d), eng)$y_hat
  }
  v <- c(f(1, ~w), f(2, ~w), f(1, ~w1), f(2, ~w1))
  expect_lt(diff(range(v)), 1e-6)
  ref <- tilt_ref(d, "y", ~ x1 + x2, ~x1, w = d$w, type = "rki")
  expect_lt(abs(v[1] - ref$mean_weighted), 0.03)

  a <- nmar(y ~ x2 | x1, d, eng)$y_hat
  d$y <- 1e5 * d$y
  expect_equal(nmar(y ~ x2 | x1, d, eng)$y_hat / 1e5, a, tolerance = 1e-5)
})

test_that("a loose stopping_threshold is reduced with a warning (T4)", {
  d <- gen_tilt(400, 10)
  expect_warning(a <- fit_tilt(y ~ x2 | x1, d, stopping_threshold = 1), "stopping_threshold")
  expect_equal(a$y_hat, fit_tilt(y ~ x2 | x1, d)$y_hat, tolerance = 1e-3)
  expect_gt(abs(a$y_hat - mean(d$y, na.rm = TRUE)), 0.05)
  expect_no_warning(nmar(y ~ x2 | x1, d, exptilt_engine(variance_method = "none")))
})
