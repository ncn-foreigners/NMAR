skip_on_cran()
skip_if_not_installed("survey")

d <- tools_data()
des <- tools_design(d)
f <- f_tools
engines <- tools_engines()
fits <- tools_fits(d)
ps <- function(...) tools_ps(d, ...)

test_that("nmar_replicate() has weights that reproduce the mean and its standard error", {
  jk <- survey::as.svrepdesign(des, type = "JKn", mse = TRUE)
  for (n in c("calib", "el", "exptilt", "riddles", "selection", "imputation")) {
    x <- quiet(nmar(f, des, engines[[n]]))
    r <- quiet(nmar_replicate(x, replicates = jk, refit = FALSE))
    expect_equal(r$estimates[["mean"]], x$y_hat, tolerance = 1e-8, label = n)
    expect_equal(r$se[["mean"]], x$se, tolerance = 0.05, label = n)
    m <- survey::svymean(~ly, r$design)
    if (n %in% c("calib", "el", "selection")) {
      expect_equal(as.numeric(m), x$y_hat, tolerance = 1e-8, label = n)
      # one Newton step does not reproduce the totals of "selection" exactly
      expect_equal(as.numeric(survey::SE(m)), r$se[["mean"]], label = n,
                   tolerance = if (n == "selection") 0.02 else 1e-6)
    }
    expect_false(any(grepl("Y1", capture.output(print(r)))))
  }
  x <- quiet(nmar(f, des, method_calib()))
  a <- quiet(nmar_replicate(x, type = "subbootstrap", B = 40, seed = 1))
  expect_equal(a$n_onestep, 0)
  expect_equal(as.numeric(survey::SE(survey::svymean(~ly, a$design))), a$se[["mean"]],
               tolerance = 1e-6)
  # data frame without weights
  r <- quiet(nmar_replicate(fits$el, type = "subbootstrap", B = 60, seed = 1, refit = FALSE))
  expect_equal(r$se[["mean"]], fits$el$se, tolerance = 0.35)
  expect_equal(nrow(r$design$variables), sum(!is.na(d$ly)))
  expect_identical(names(r$design$variables), names(d))
  x <- quiet(nmar(f, d, method_calib(variance = "finite")))
  expect_error(nmar_replicate(x), "superpopulation")
})
