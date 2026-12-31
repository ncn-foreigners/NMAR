skip_on_cran()
skip_if_not_installed("survey")

d <- tools_data()
des <- tools_design(d)
f <- f_tools
engines <- tools_engines()
fits <- tools_fits(d)
ps <- function(...) tools_ps(d, ...)

test_that("the converted fit has the mean and standard error of nmar()", {
  same <- function(x, label) {
    o <- quiet(as_ps(x))
    expect_equal(o$estimates[["mean"]], x$y_hat, tolerance = 1e-8, label = label)
    expect_equal(o$se[["mean"]], x$se, tolerance = 1e-6, label = label)
    b <- o$xi[ns(".idx_gamma")(o$d)]
    names(b) <- sub("^resp:", "", names(b))
    expect_equal(b[names(coef(x))], coef(x), tolerance = 1e-8, label = label)
  }
  f1 <- ly ~ gender + age + hhsize + distB | gender + hhsize + distB   # one instrument
  for (n in names(fits)) same(fits[[n]], n)
  tot <- tools_totals(d)
  for (n in c("calib", "el", "exptilt", "riddles", "selection", "imputation")) {
    same(quiet(nmar(f, des, engines[[n]])), paste(n, "design"))
    same(quiet(nmar(f1, d, engines[[n]], weights = w)), paste(n, "weights"))
  }
  same(quiet(nmar(f, des, method_calib(totals = tot * 1.02))), "calib, totals")
  same(quiet(nmar(f, des, method_selection(estimator = "calibration", totals = tot))),
       "selection, totals")
  same(quiet(nmar(f, des, method_el(auxiliary_means = tot[-1] / tot[[1]], n_total = tot[[1]],
                                    variance_method = "linearization"))), "el, means")
})

test_that("a refit without standard errors has the same solution and mean", {
  dl <- c(age = 0.01)
  for (n in c("calib", "el", "exptilt", "riddles", "selection", "imputation")) {
    o <- as_ps(fits[[n]])
    r <- ns(".refit_delta")(o, dl, o$xi)
    m <- ns(".refit_delta")(o, dl, o$xi, "mean")
    expect_true(r$converged, label = n)
    expect_identical(ns(".refit_delta")(o, dl, o$xi, "xi")$xi, r$xi, label = n)
    expect_equal(m$xi, r$xi, tolerance = 1e-14, label = n)
    expect_equal(m$estimates[[1L]], r$estimates[[1L]], tolerance = 1e-12, label = n)
  }
})

test_that("direct effects are part of the equations of Morikawa and Kim", {
  o <- as_ps(fits$exptilt)
  dl <- c(age = 0.01)
  r <- ns(".refit_delta")(o, dl, o$xi)
  expect_true(r$converged)
  q <- ns(".q_mk")(unname(r$xi), r$d)
  expect_lt(max(abs(colSums(q$R) + colSums(q$Rc))), 1e-6)
  # the same as a response model with a fixed coefficient: offset in the predictor
  e <- drop(r$d$V %*% r$xi[ns(".idx_gamma")(r$d)][1:4]) + 0.01 * r$d$X[, "age"] +
    r$xi[[length(r$xi)]] * r$d$y
  expect_equal(unname(r$p_obs), unname(plogis(e)), tolerance = 1e-10)
})
