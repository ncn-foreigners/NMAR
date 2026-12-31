sim_inf <- function(ay, az = 0, N = 20000, m = 2000, seed = 1) {
  set.seed(seed)
  v <- rbinom(N, 1, .4)
  z <- rnorm(N)
  y <- 2 + .4 * v + .8 * z + rnorm(N)
  R <- runif(N) < plogis(1.33 + .3 * v - .5 * y)
  p <- exp(ay * y + az * z)
  p <- pmin(m * p / sum(p), 1)
  I <- runif(N) < p
  list(d = data.frame(v, z, y = ifelse(R, y, NA), w = 1 / p)[I, ], ybar = mean(y),
       tot = c("(Intercept)" = N, v = sum(v), z = sum(z)))
}

test_that("informative = TRUE with constant weights changes nothing", {
  s <- sim_ps(1200, seed = 2)
  d <- transform(s$data, w = 7)
  for (m in list(list("sample", "calibration"), list("sample", "chang_kott"),
                 list("respondents", "chang_kott"), list("respondents", "mip"))) {
    a <- list(f_out, f_resp, d, 7 * s$totals, weights = "w", model = m[[1]],
              method = m[[2]], imputation = "mean")
    f0 <- do.call(ps_nmar, a)
    f1 <- do.call(ps_nmar, c(a, informative = TRUE))
    expect_equal(coef(f1), coef(f0), tolerance = 1e-7)
    expect_equal(f1$se[1:3], f0$se[1:3], tolerance = 1e-6)
    expect_equal(vcov(f1), vcov(f0), tolerance = 1e-6)
  }
})

test_that("weighted scores have correct analytic Jacobians", {
  s <- sim_inf(.3, N = 4000, m = 800)
  num <- ns(".num_jac")
  for (l in c("logit", "probit")) {
    for (m in list(list("sample", "calibration"), list("sample", "chang_kott"),
                   list("respondents", "mip"))) {
      f <- suppressWarnings(ps_nmar(y ~ v + z, ~ v, s$d, s$tot, weights = "w",
        model = m[[1]], method = m[[2]], imputation = "mean", link = l,
        informative = TRUE))
      x <- unname(f$xi) * (1 + .01 * (-1)^seq_along(f$xi))
      M <- if (m[[2]] == "chang_kott") ns(".ck_M")(x, f$d)
      A <- ns(".A_stack")(x, f$d, M)
      N <- num(function(z) ns(".U_stack")(z, f$d, M), x, typ = f$d$typ)
      expect_lt(max(abs(A - N) / apply(abs(N), 1, max)), 1e-7)
    }
  }
  for (fam in c("binomial", "poisson")) {
    r <- sim_resp(fam, n = 1500)
    set.seed(1)
    r$data$w <- exp(rnorm(1500, 1, .5))
    f <- ps_nmar(y ~ v + z, ~ v, r$data, c("(Intercept)" = 2 * sum(r$data$w)),
                 weights = "w", model = "respondents", method = "mip",
                 family = fam, informative = TRUE, imputation = "mean")
    x <- unname(f$xi) + .01
    N <- num(function(z) ns(".U_stack")(z, f$d), x, typ = f$d$typ)
    expect_lt(max(abs(ns(".A_stack")(x, f$d) - N) / apply(abs(N), 1, max)), 1e-7)
  }
})

test_that("weighted fit removes the bias of Y2 and Y3, and the test detects it", {
  s <- sim_inf(.8, N = 60000, m = 9000, seed = 4)
  a <- list(y ~ v + z, ~ v, s$d, s$tot, weights = "w", imputation = "mean",
            sampling = "poisson")
  for (m in c("sample", "respondents")) {
    expect_warning(f0 <- do.call(ps_nmar, c(a, model = m)), "informative = TRUE")
    f1 <- do.call(ps_nmar, c(a, model = m, informative = TRUE))
    expect_equal(f1$estimates["Y1"], f0$estimates["Y1"])
    e0 <- f0$estimates[c("Y2", "Y3")] - s$ybar
    e1 <- f1$estimates[c("Y2", "Y3")] - s$ybar
    expect_true(all(e0 > .2))
    expect_true(all(abs(e1) < 3 * f1$se[2:3]))
    expect_lt(f0$informative_test[["p.value"]], 1e-6)
    expect_null(f1$informative_test)
  }
  expect_output(print(summary(f1)), "fitted with the sampling weights")
  expect_output(print(nmar_diagnostics(f0)), "Noninformative sampling")
})

test_that("weights related to covariates only do not trigger the test", {
  s <- sim_inf(0, .5, seed = 3)
  f <- expect_silent(ps_nmar(y ~ v + z, ~ v, s$d, s$tot, weights = "w",
                             imputation = "mean"))
  expect_gt(f$informative_test[["p.value"]], .01)
  expect_equal(f$informative_test[["df"]], 4)
  expect_null(ps_nmar(y ~ v + z, ~ v, transform(s$d, w = 9), s$tot, weights = "w",
                      imputation = "mean")$informative_test)
})

test_that("functions that need the sample distribution refuse informative fits", {
  skip_on_cran() # slow
  s <- sim_inf(.3)
  f <- ps_nmar(y ~ v + z, ~ v, s$d, s$tot, weights = "w", imputation = "mean",
               informative = TRUE)
  expect_error(nmar_boot(f, B = 5), "informative")
  expect_named(nmar_gof(f)$statistic, "Wald")
  expect_error(ps_nmar(y ~ v + z, ~ v, s$d, s$tot, weights = "w", method = "mle",
                       informative = TRUE), "not available")
  # the other tools work
  expect_s3_class(nmar_sensitivity(f), "nmar_sensitivity")
  expect_s3_class(nmar_weak_ci(f), "nmar_weak_ci")
  expect_s3_class(nmar_bias(f), "nmar_bias")
})
