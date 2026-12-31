# A response covariate that is a linear combination of terms left of `|`, such as u in
# y ~ poly(u, 3) + z | u. The model is the same as with u and two columns that are
# orthogonal to it, so the results must be the same.

redundant_data <- function(n = 600) {
  set.seed(7)
  u <- runif(n, -1, 1)
  z <- rnorm(n)
  w <- runif(n, 1, 3)
  y <- z + cos(2 * u) + exp(u) + rnorm(n)
  y[runif(n) > plogis(0.3 + 0.3 * u + 0.4 * y)] <- NA
  B <- qr.resid(qr(cbind(1, u)), cbind(u^2, u^3))
  data.frame(u, z, w, y, b1 = B[, 1L], b2 = B[, 2L])
}

redundant_engines <- function() {
  list(method_exptilt("morikawa"), method_exptilt("riddles"), method_selection("likelihood"),
       method_selection("calibration"), method_calib())
}

test_that("polynomials of a response covariate can stand left of `|`", {
  d <- redundant_data()
  for (e in redundant_engines()) {
    a <- nmar(y ~ poly(u, 3) + z | u, d, method = e)
    b <- nmar(y ~ b1 + b2 + z | u, d, method = e)
    expect_equal(a$y_hat, b$y_hat, tolerance = 1e-5)
    expect_equal(se(a), se(b), tolerance = 1e-4)
    expect_equal(unname(coef(a)), unname(coef(b)), tolerance = 1e-4)
    expect_true("u" %in% names(coef(a)))
  }
})

test_that("the redundant column is left out with weights too, also if the user repeats it", {
  d <- redundant_data()
  a <- nmar(y ~ poly(u, 3) + z | u, d, method = method_exptilt(), weights = w)
  b <- nmar(y ~ b1 + b2 + z | u, d, method = method_exptilt(), weights = w)
  r <- nmar(y ~ u + poly(u, 3) + z | u, d, method = method_exptilt(), weights = w)
  expect_equal(c(a$y_hat, se(a)), c(b$y_hat, se(b)), tolerance = 1e-5)
  expect_equal(c(r$y_hat, se(r)), c(b$y_hat, se(b)), tolerance = 1e-5)
})

test_that("tools work with a redundant column", {
  d <- redundant_data()
  new <- d[1:20, ]
  for (e in list(method_exptilt(), method_selection("calibration"))) {
    a <- nmar(y ~ poly(u, 3) + z | u, d, method = e)
    b <- nmar(y ~ b1 + b2 + z | u, d, method = e)
    expect_equal(unname(predict(a, new)), unname(predict(b, new)), tolerance = 1e-4)
    f <- function(x) nmar_diagnostics(x)$first_stage$F
    expect_true(is.finite(f(a)))
    expect_equal(f(a), f(b), tolerance = 1e-5)
    g <- function(x) nmar_gof(x, B = 5, seed = 1)$statistic
    expect_equal(g(a), g(b), tolerance = 1e-3)
  }
})

test_that("a combination of response covariates is no instrument", {
  d <- redundant_data()
  for (e in redundant_engines()) {
    expect_error(nmar(y ~ I(2 * u) | u, d, method = e), "not identified|no covariate outside")
  }
})

test_that("other linearly dependent terms remain errors", {
  d <- redundant_data()
  expect_error(nmar(y ~ z + I(3 * z) | u, d, method = method_exptilt()), "Linearly dependent terms")
  # v equals 2 u among respondents only: it cannot be left out for nonrespondents
  d$v <- 2 * d$u + ifelse(is.na(d$y), d$z^2, 0)
  expect_error(nmar(y ~ v + z | u, d, method = method_exptilt()), "Linearly dependent terms")
})

test_that("a factor that combines a response covariate with another one can be used", {
  set.seed(5)
  n <- 2000
  g <- factor(sample(c("a", "b", "c"), n, TRUE))
  h <- factor(sample(c("p", "q"), n, TRUE))
  y <- rbinom(n, 1, plogis((g == "b") - 1.5 * (h == "p")))
  y[runif(n) > plogis(0.2 + 0.7 * y)] <- NA
  d <- data.frame(y, g, h, gh = interaction(g, h))
  for (e in list(method_exptilt(family = binomial()), method_exptilt_categorical("cells"))) {
    a <- nmar(y ~ gh | g, d, method = e)
    b <- nmar(y ~ g * h | g, d, method = e)
    expect_equal(unname(a$y_hat), unname(b$y_hat), tolerance = 1e-5)
    expect_equal(unname(se(a)), unname(se(b)), tolerance = 1e-4)
  }
})
