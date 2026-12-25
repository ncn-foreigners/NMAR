test_that("the calibration fit solves (15a)-(15b) and (18a)-(18b)", {
  s <- sim_ps()
  for (l in c("logit", "probit", "cloglog")) {
    fit <- ps_nmar(f_out, f_resp, s$data, s$totals, link = l, target = exp, seed = 1)
    x <- unname(fit$xi)
    expect_true(fit$converged)
    expect_lt(max(abs(ns(".h_cal")(x, fit$d)) / fit$d$N), 1e-8)
    S <- ns(".scores_theta")(x, fit$d)
    expect_lt(max(abs(colSums(S)) / colSums(abs(S))), 1e-9)
    expect_equal(sum(weights(fit)), fit$N, tolerance = 1e-9)
  }
})

test_that("results do not depend on the scale of the outcome or covariates", {
  s <- sim_ps()
  a <- ps_nmar(f_out, f_resp, s$data, s$totals, imputation = "mean")
  d2 <- s$data
  d2$ly <- d2$ly * 1e4
  d2$age <- d2$age / 1e3
  t2 <- s$totals
  t2["age"] <- t2["age"] / 1e3
  b <- ps_nmar(f_out, f_resp, d2, t2, imputation = "mean")
  expect_equal(b$estimates / 1e4, a$estimates, tolerance = 1e-7)
  expect_equal(b$se[1:3] / 1e4, a$se[1:3], tolerance = 1e-5)
})

test_that("parameters do not depend on the nonrespondents' covariates", {
  s <- sim_ps()
  d2 <- s$data
  d2[is.na(d2$ly), c("gender", "age", "earners", "hhsize", "distB")] <- NA
  a <- ps_nmar(f_out, f_resp, s$data, s$totals, imputation = "mean")
  b <- ps_nmar(f_out, f_resp, d2, s$totals, imputation = "mean")
  expect_equal(a$xi, b$xi)
  expect_equal(a$estimates["Y3"], b$estimates["Y3"])
  expect_equal(a$se["Y3_sandwich"], b$se["Y3_sandwich"])
  expect_true(is.na(b$estimates["Y2"]) && is.na(b$se["Y2_sandwich"]))
})

test_that("large samples recover gamma_y and the mean", {
  s <- sim_ps(n = 20000, seed = 3)
  tr <- mean(exp(s$ly))
  for (m in c("calibration", "chang_kott")) {
    fit <- ps_nmar(f_out, f_resp, s$data, s$totals, target = exp, method = m,
                   imputation = "mean")
    expect_lt(abs(fit$coefficients$response["ly"] + 0.8) /
                sqrt(vcov(fit)["resp:ly", "resp:ly"]), 4)
    expect_true(all(abs(fit$estimates[1:3] - tr) / fit$se[1:3] < 4))
  }
})

test_that("a just-identified Chang-Kott fit equals the calibration fit", {
  s <- sim_ps()
  f1 <- ly ~ gender + age + hhsize + distB
  a <- ps_nmar(f1, f_resp, s$data, s$totals, imputation = "mean")
  b <- ps_nmar(f1, f_resp, s$data, s$totals, imputation = "mean",
               method = "chang_kott", calib = ~ gender + age + hhsize + distB)
  expect_equal(a$xi, b$xi, tolerance = 1e-6)
  expect_equal(a$se[1:3], b$se[1:3], tolerance = 1e-5)
})

test_that("the respondents' likelihood does not identify the sign of gamma_y", {
  skip_on_cran() # slow
  s <- sim_ps(500)
  fit <- ps_nmar(f_out, f_resp, s$data, s$totals)
  x <- unname(fit$xi)
  m <- ns(".mirror")(x, fit$d)
  expect_equal(ns(".ll_resp")(x, fit$d), ns(".ll_resp")(m, fit$d), tolerance = 1e-12)
  expect_equal(m[length(m)], -x[length(x)])
  expect_message(ml <- ps_nmar(f_out, f_resp, s$data, s$totals, method = "mle"),
                 "diagnosis only")
  if (ml$converged) {
    expect_gte(ns(".ll_resp")(unname(ml$xi), ml$d), ns(".ll_resp")(x, fit$d))
  }
})

test_that("unequal weights: donor weighting and both design approximations", {
  s <- sim_ps(3000, seed = 5)
  s$data$w <- 1 + s$data$hhsize
  tot <- colSums(model.matrix(~ gender + age + earners + hhsize + distB, s$data) *
                   s$data$w)
  a <- ps_nmar(f_out, f_resp, s$data, tot, weights = "w", imputation = "mean")
  b <- ps_nmar(f_out, f_resp, s$data, tot, weights = "w", imputation = "mean",
               sampling = "poisson")
  expect_equal(a$estimates, b$estimates)
  expect_lt(a$se["Y2_sandwich"], b$se["Y2_sandwich"])
  expect_equal(unname(a$estimates["Y3"]), unname(a$estimates["Y2"]), tolerance = 0.01)
})

test_that("the respondents'-model route recovers the truth", {
  skip_on_cran() # slow
  for (f in c("gaussian", "binomial", "poisson", "Gamma")) {
    r <- sim_resp(f, 8000, seed = 2)
    fam <- if (f == "Gamma") Gamma("log") else f
    for (m in c("chang_kott", "mip")) {
      fit <- ps_nmar(y ~ v + z, ~ v, r$data,
                     if (m == "mip") r$totals[1] else r$totals,
                     model = "respondents", family = fam, method = m,
                     imputation = "mean")
      expect_true(fit$converged)
      expect_true(all(abs(fit$estimates[1:3] - mean(r$y)) / fit$se[1:3] < 4))
      j <- length(fit$xi)
      expect_lt(abs(fit$xi[j] - r$gy) / sqrt(vcov(fit)[j, j]), 4)
    }
    g <- glm(y ~ v + z, fam, r$data)
    expect_equal(unname(fit$xi[1:3]), unname(coef(g)), tolerance = 1e-6)
  }
})
