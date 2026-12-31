# el_engine(): complementary log-log link, and auxiliary means of another survey

el_data_ext <- function(n = 1500, link = stats::plogis, seed = 11) {
  set.seed(seed)
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), g = factor(sample(c("a", "b"), n, TRUE)))
  d$y <- 1 + d$x1 + 0.5 * d$x2 + 0.3 * (d$g == "b") + rnorm(n)
  d$y[runif(n) > link(0.6 - 0.4 * d$y + 0.2 * d$x2)] <- NA
  d
}

test_that("cloglog agrees with calib_engine() and with psnmar", {
  d <- el_data_ext(link = function(e) 1 - exp(-exp(e)))
  e <- nmar(y ~ x1 + x2 | x2, d, el_engine(family = "cloglog"))
  k <- nmar(y ~ x1 + x2 | x2, d, calib_engine(link = "cloglog"))
  expect_equal(e$y_hat, k$y_hat, tolerance = 1e-7)
  expect_equal(e$se, k$se, tolerance = 1e-6)
  p <- quiet(ps_nmar(y ~ x1 + x2, ~x2, d, "sample", method = "el", link = "cloglog",
                     imputation = "mean"))
  expect_equal(unname(coef(e)["y"]), unname(coef(p)["resp:y"]), tolerance = 1e-6)
  # more totals than parameters: the same as with the functions of the link
  own <- list(name = "own", linkinv = function(e) -expm1(-exp(e)),
              mu.eta = function(e) exp(e - exp(e)), score_eta = function(eta, delta) NULL)
  a <- nmar(y ~ x1 + x2 + g | x2, d, el_engine(family = "cloglog"))
  b <- nmar(y ~ x1 + x2 + g | x2, d, el_engine(family = own))
  expect_equal(a$y_hat, b$y_hat, tolerance = 1e-6)
  expect_equal(a$se, b$se, tolerance = 1e-4)
})

test_that("the score of the cloglog family is the derivative of the log-likelihood", {
  f <- cloglog_family()
  eta <- c(-4, -0.5, 0.3, 1.2)
  for (delta in 0:1) {
    l <- function(e) stats::dbinom(delta, 1, f$linkinv(e), log = TRUE)
    expect_equal(f$score_eta(eta, delta), (l(eta + 1e-5) - l(eta - 1e-5)) / 2e-5,
                 tolerance = 1e-7)
  }
  num <- (f$linkinv(eta + 1e-5) - f$linkinv(eta - 1e-5)) / 2e-5
  expect_equal(f$mu.eta(eta), num, tolerance = 1e-7)
  num <- (f$mu.eta(eta + 1e-5) - f$mu.eta(eta - 1e-5)) / 2e-5
  expect_equal(f$d2mu.deta2(eta), num, tolerance = 1e-7)
})

test_that("means of another survey: the same as calib_engine() with external totals", {
  d <- el_data_ext()
  N <- nrow(d)
  m <- c(x1 = 0.05, x2 = -0.02)
  V <- matrix(c(4, 1, 1, 3) / 1000, 2, dimnames = list(names(m), names(m)))
  known <- nmar(y ~ x1 + x2 | x2, d, el_engine(auxiliary_means = m, n_total = N))
  e <- nmar(y ~ x1 + x2 | x2, d,
            el_engine(auxiliary_means = nmar_totals(m, vcov = V), n_total = N))
  k <- nmar(y ~ x1 + x2 | x2, d, calib_engine(
    totals = list(c("(Intercept)" = N), nmar_totals(N * m, vcov = N^2 * V))))
  expect_equal(e$y_hat, known$y_hat)
  expect_equal(e$y_hat, k$y_hat, tolerance = 1e-7)
  expect_equal(e$se, k$se, tolerance = 1e-6)
  expect_gt(e$se, 1.1 * known$se)
  expect_equal(nmar_bias(e)$estimates, nmar_bias(k)$estimates, tolerance = 1e-5)
})

test_that("svymean() of another survey, with a factor and in a survey design", {
  skip_if_not_installed("survey")
  d <- el_data_ext()
  set.seed(5)
  o <- data.frame(x1 = rnorm(600), x2 = rnorm(600),
                  g = factor(sample(c("a", "b"), 600, TRUE)), w = runif(600, 1, 3))
  s <- survey::svymean(~ x1 + x2 + g, survey::svydesign(ids = ~1, weights = ~w, data = o))
  expect_silent(e <- nmar(y ~ x1 + x2 + g | x2, d, el_engine(auxiliary_means = s)))
  m <- coef(s)[c("x1", "x2", "gb")]
  expect_equal(e$y_hat, nmar(y ~ x1 + x2 + g | x2, d, el_engine(auxiliary_means = m))$y_hat)
  r <- quiet(nmar_replicate(e, type = "subbootstrap", B = 300, seed = 1))
  expect_equal(unname(r$se["mean"]), e$se, tolerance = 0.12)
  des <- survey::svydesign(ids = ~1, strata = ~g, weights = ~w, data = transform(d, w = 2))
  expect_silent(a <- nmar(y ~ x1 + x2 | x2, des, el_engine(auxiliary_means = s)))
  b <- nmar(y ~ x1 + x2 | x2, des, el_engine(auxiliary_means = m[1:2]))
  expect_equal(a$y_hat, b$y_hat)
  expect_gt(a$se, b$se)
})

test_that("the bootstrap says that it takes the means as known", {
  d <- el_data_ext(400)
  m <- nmar_totals(c(x1 = 0, x2 = 0), vcov = c(0.01, 0.01))
  set.seed(1)
  expect_warning(nmar(y ~ x1 + x2 | x2, d, el_engine(
    auxiliary_means = m, variance_method = "bootstrap", bootstrap_reps = 20)), "as known")
  expect_error(el_engine(auxiliary_means = "sample"), "auxiliary_means")
})
