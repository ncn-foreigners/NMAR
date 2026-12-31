skip_on_cran()
skip_if_not_installed("survey")

d <- tools_data()
des <- tools_design(d)
f <- f_tools
engines <- tools_engines()
fits <- tools_fits(d)
ps <- function(...) tools_ps(d, ...)

test_that("nmar_totals() and nmar_family() work in the engines", {
  tot <- tools_totals(d)
  V <- diag(c(0, (0.01 * tot[-1])^2))
  dimnames(V) <- list(names(tot), names(tot))
  a <- quiet(nmar(f, des, method_calib(totals = tot)))
  b <- quiet(nmar(f, des, method_calib(totals = nmar_totals(tot, V))))
  expect_equal(a$y_hat, b$y_hat, tolerance = 0.01)
  expect_gt(b$se, a$se)
  expect_equal(as_ps(b)$se[["mean"]], b$se, tolerance = 1e-6)
  mix <- quiet(nmar(f, des, method_calib(totals = list(tot[c("(Intercept)", "age")], "sample"))))
  expect_true(is.finite(mix$se))
  skip_if_not_installed("distributions3")
  nb <- nmar_family(function(mu, size) distributions3::NegativeBinomial(mu = mu, size = size),
                  link = "log")
  set.seed(1)
  n <- 1500
  z <- data.frame(x = rnorm(n), v = rbinom(n, 1, 0.5))
  z$y <- rnbinom(n, mu = exp(1 + 0.4 * z$x + 0.1 * z$v), size = 2)
  z$y[runif(n) > plogis(1.2 - 0.2 * z$y)] <- NA
  x <- quiet(nmar(y ~ x + v | v, z, method_exptilt(family = nb)))
  expect_equal(x$y_hat, 3.1, tolerance = 0.15)
  expect_true(is.finite(x$se))
})
