skip_on_cran()
skip_if_not_installed("survey")

d <- tools_data()
des <- tools_design(d)
f <- f_tools
engines <- tools_engines()
fits <- tools_fits(d)
ps <- function(...) tools_ps(d, ...)

test_that("nmar_bias() compares with the mean of nmar()", {
  r <- nmar_bias(ps(model = "respondents", method = "chang_kott"))
  o <- nmar_bias(fits$calib)
  expect_equal(unname(o$estimates), unname(r$estimates), tolerance = 1e-4)
  for (n in names(fits)) {
    o <- nmar_bias(fits[[n]])
    expect_equal(o$estimates[2, 1], fits[[n]]$y_hat, tolerance = 1e-8, label = n)
    expect_equal(o$estimates[2, 2], fits[[n]]$se, tolerance = 1e-6, label = n)
    expect_equal(o$estimates[3, 1], o$estimates[1, 1] - o$estimates[2, 1], tolerance = 1e-8)
    expect_gt(o$estimates[3, 2], 0)
  }
  # the standard errors do not depend on the origin of the outcome
  d2 <- transform(d, ly = ly + 500)
  des2 <- update(des, ly = ly + 500)
  tot <- tools_totals(d)
  one <- function(e, dat, dat2) {
    a <- nmar_bias(quiet(nmar(f, dat, e)))$estimates
    b <- nmar_bias(quiet(nmar(f, dat2, e)))$estimates
    expect_equal(b[, 2], a[, 2], tolerance = 1e-3)
    expect_equal(b[3, 1], a[3, 1], tolerance = 1e-3)
  }
  for (n in c("calib", "el", "exptilt", "riddles", "selection")) one(engines[[n]], d, d2)
  for (n in c("calib", "exptilt", "selection")) one(engines[[n]], des, des2)
  one(method_calib(totals = tot), des, des2)
  one(method_calib(variance = "finite"), d, d2)
  one(method_exptilt(variance = "finite"), d, d2)
})
