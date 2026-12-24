# The core against the EL engine of 0.2.0. With as many totals as response
# parameters both solve the same calibration equations.
gen_core <- function(seed, n = 1500, link = plogis) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + 0.5 * x1 + 0.8 * x2 + rnorm(n, 0, 0.8)
  r <- runif(n) < link(0.9 + 0.3 * x1 - 0.5 * y)
  data.frame(y = ifelse(r, y, NA), x1, x2, w = runif(n, 1, 4))
}
core_fit <- function(d, ..., link = "logit") {
  ps_nmar(y ~ x1 + x2, ~ x1, d, "sample", model = "respondents", link = link,
          imputation = "mean", ...)
}
el_coef <- function(fit) {
  b <- coef(fit)
  unname(b[c("(Intercept)", "x1", "y")])
}

test_that("calibration and EL reproduce the EL engine for independent samples", {
  for (link in c("logit", "probit")) {
    d <- gen_core(4, link = if (link == "logit") plogis else pnorm)
    a <- nmar(y ~ x1 + x2 | x1, d, el_engine(family = link, variance_method = "none"))
    for (m in c("chang_kott", "el")) {
      b <- core_fit(d, link = link, method = m)
      expect_equal(unname(b$estimates["Y1"]), a$y_hat, tolerance = 1e-6)
      expect_equal(unname(utils::tail(coef(b), 3)), el_coef(a), tolerance = 1e-5)
    }
  }
})

test_that("calibration and EL reproduce the EL engine for survey designs", {
  skip_if_not_installed("survey")
  d <- gen_core(5)
  s <- survey::svydesign(ids = ~1, weights = ~w, data = d)
  a <- nmar(y ~ x1 + x2 | x1, s, el_engine(variance_method = "none"))
  for (m in c("chang_kott", "el")) {
    b <- core_fit(d, weights = "w", method = m)
    expect_equal(unname(b$estimates["Y1"]), a$y_hat, tolerance = 1e-6)
    expect_equal(unname(utils::tail(coef(b), 3)), el_coef(a), tolerance = 1e-5)
  }
})

test_that("known totals reproduce the EL engine with auxiliary_means", {
  d <- gen_core(6)
  mu <- c(x1 = 0, x2 = 0)
  a <- nmar(y ~ x1 + x2 | x1, d, el_engine(auxiliary_means = mu, variance_method = "none"))
  b <- ps_nmar(y ~ x1 + x2, ~ x1, d, nrow(d) * c("(Intercept)" = 1, mu), method = "chang_kott",
               model = "respondents", imputation = "mean")
  expect_equal(unname(b$estimates["Y1"]), a$y_hat, tolerance = 1e-6)
})
