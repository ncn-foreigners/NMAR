skip_on_cran()
skip_if_not_installed("survey")

d <- tools_data()
des <- tools_design(d)
f <- f_tools
engines <- tools_engines()
fits <- tools_fits(d)
ps <- function(...) tools_ps(d, ...)

test_that("nmar_sensitivity() starts at the result of nmar() and follows ps_nmar()", {
  pairs <- list(calib = list("chang_kott", "respondents", "Y1"),
                riddles = list("mip", "respondents", "Y2"),
                selection = list("calibration", "sample", "Y1"),
                imputation = list("calibration", "sample", "Y2"))
  for (n in names(pairs)) {
    p <- pairs[[n]]
    r <- nmar_sensitivity(ps(method = p[[1]], model = p[[2]]), phi = c(0, 0.5, 1))
    o <- nmar_sensitivity(fits[[n]], phi = c(0, 0.5, 1))
    expect_equal(o$path$mean, r$path[[p[[3]]]], tolerance = 1e-5, label = n)
    expect_equal(o$path$se_mean, r$path[[paste0("se_", p[[3]])]], tolerance = 1e-3, label = n)
    expect_equal(o$path$kappa, r$path$kappa, tolerance = 1e-5, label = n)
    # Y1 is divided by N, the mean of nmar() by the sum of the weights. They differ here
    # for "calib", which does not reproduce N exactly with a direct effect.
    expect_equal(o$local[, "mean"], r$local[, p[[3]]], label = n,
                 tolerance = if (n == "calib") 0.1 else 1e-3)
  }
  for (n in c("regression", "el", "exptilt", "probit")) {
    o <- nmar_sensitivity(fits[[n]], phi = c(0, 1))
    k <- o$path$kappa == 0
    expect_equal(o$path$mean[k], fits[[n]]$y_hat, tolerance = 1e-7, label = n)
    expect_equal(o$path$se_mean[k], fits[[n]]$se, tolerance = 1e-5, label = n)
    expect_equal(o$path$gamma_y[!k], 0, tolerance = 1e-5, label = n)
    expect_true(all(o$path$converged))
  }
  o <- nmar_sensitivity(fits$calib, phi = c(0, 1))
  expect_false(any(grepl("Y1|Y2", capture.output(print(o)))))
  expect_silent(plot(o))
  expect_equal(o$ppma$mean[o$ppma$phi == 1], fits$calib$y_hat, tolerance = 1e-7)
})
