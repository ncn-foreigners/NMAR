test_that("transformed covariates, awkward levels and local functions work (T6)", {
  skip_on_cran() # slow
  d <- gen_tilt(400, 1)
  d$grp <- factor(rep_len(c("18-29", "30 to 49", "50+"), nrow(d)))
  d$ex2 <- exp(d$x2)
  d$x2sq <- d$x2^2
  d$g2 <- as.numeric(d$grp == "30 to 49")
  d$g3 <- as.numeric(d$grp == "50+")

  expect_equal(fit_tilt(y ~ exp(x2) | x1, d)$y_hat, fit_tilt(y ~ ex2 | x1, d)$y_hat, tolerance = 1e-8)
  expect_equal(fit_tilt(y ~ x2 + grp | x1, d)$y_hat, fit_tilt(y ~ x2 + g2 + g3 | x1, d)$y_hat, tolerance = 1e-8)
  expect_equal(fit_tilt(y ~ x2 | x1 + grp, d)$y_hat, fit_tilt(y ~ x2 | x1 + g2 + g3, d)$y_hat, tolerance = 1e-8)

  local_fit <- function() {
    sq <- function(v) v^2
    fit_tilt(y ~ x2 + sq(x2) | x1, d)$y_hat
  }
  expect_equal(local_fit(), fit_tilt(y ~ x2 + x2sq | x1, d)$y_hat, tolerance = 1e-8)
})
