test_that("collinear covariates are dropped with a warning", {
  s <- sim_ps(800)
  s$data$age2 <- 2 * s$data$age + 1
  expect_warning(
    a <- ps_nmar(update(f_out, . ~ . + age2), f_resp, s$data, s$totals,
                 imputation = "mean"), "age2")
  b <- ps_nmar(f_out, f_resp, s$data, s$totals, imputation = "mean")
  expect_equal(a$estimates, b$estimates)
  expect_equal(a$se, b$se)
  expect_true(is.na(a$coefficients$outcome["age2"]))
  expect_identical(a$aliased$outcome, "age2")
})

test_that("lack of identification is an error", {
  s <- sim_ps(500)
  expect_error(ps_nmar(f_out, f_resp, s$data,
                       s$totals[c("(Intercept)", "gender", "hhsize", "distB")]),
               "not identified")
  # an 'instrument' that is a linear combination of response covariates
  s$data$g2 <- 1 - s$data$gender
  tot <- c(s$totals, g2 = sum(1 - s$data$gender))
  expect_error(suppressWarnings(
    ps_nmar(ly ~ g2 + hhsize, ~ gender + hhsize, s$data,
            tot[c("(Intercept)", "gender", "hhsize", "g2")])), "not identified")
  r <- sim_resp("binomial", 500)
  expect_error(ps_nmar(y ~ v, ~ v, r$data, r$totals[1], model = "respondents",
                       family = binomial, method = "mip"), "functional form")
})

test_that("impossible totals and weights are errors", {
  s <- sim_ps(500)
  bad <- s$totals
  bad["age"] <- bad["age"] * 1.6
  expect_error(ps_nmar(f_out, f_resp, s$data, bad), "outside the respondents' range")
  s$data$w <- 1
  s$data$w[3] <- 0
  expect_error(ps_nmar(f_out, f_resp, s$data, s$totals, weights = "w"), "positive")
  expect_error(ps_nmar(f_out, f_resp, s$data, s$totals, weights = "nope"), "column name")
  expect_error(ps_nmar(f_out, f_resp, s$data,
                       c("(Intercept)" = sum(s$R) - 1, s$totals[-1])), "at least N")
  expect_error(ps_nmar(f_out, f_resp, s$data, c(s$totals, age = 1)), "different totals")
})

test_that("a failed fit returns no estimates", {
  s <- sim_ps(500)
  bad <- s$totals
  bad["age"] <- 0.999 * max(s$data$age[s$R]) * bad[1]
  expect_warning(f <- ps_nmar(f_out, f_resp, s$data, bad, seed = 1), "did not converge")
  expect_false(f$converged)
  expect_true(all(is.na(f$estimates[c("Y1", "Y2", "Y3")])))
  expect_true(all(is.na(coef(f))) && all(is.na(vcov(f))))
  expect_error(nmar_boot(f, B = 3), "did not converge")
  expect_error(weights(f), "did not converge")
  expect_output(print(f), "NOT converge")
  expect_output(print(summary(f)), "NOT converge")
})

test_that("separation in a binary outcome model is reported", {
  r <- sim_resp("binomial", 400)
  r$data$y <- ifelse(is.na(r$data$y), NA, as.numeric(r$data$z > 0))
  expect_warning(f <- ps_nmar(y ~ v + z, ~ v, r$data, r$totals, model = "respondents",
                              family = binomial), "separation")
  expect_false(f$converged)
})

test_that("seeds are local and results do not depend on the number of cores", {
  s <- sim_ps(500)
  set.seed(10)
  st <- .Random.seed
  fit <- ps_nmar(f_out, f_resp, s$data, s$totals, seed = 3)
  b1 <- nmar_boot(fit, B = 4, seed = 7)
  g1 <- nmar_gof(fit, B = 4, seed = 7)
  i1 <- nmar_impute(fit, M = 1, seed = 7)
  expect_identical(.Random.seed, st)
  expect_identical(RNGkind()[1], "Mersenne-Twister")
  expect_identical(fit$estimates, ps_nmar(f_out, f_resp, s$data, s$totals, seed = 3)$estimates)
  expect_identical(i1, nmar_impute(fit, M = 1, seed = 7))
  skip_on_os("windows")
  expect_identical(b1$replicates, nmar_boot(fit, B = 4, seed = 7, cores = 2)$replicates)
  expect_identical(g1$boot, nmar_gof(fit, B = 4, seed = 7, cores = 2)$boot)
})

test_that("incompatible requests are refused", {
  s <- sim_ps(300)
  expect_error(ps_nmar(f_out, f_resp, s$data, s$totals, family = binomial()), "0/1 outcome")
  expect_error(ps_nmar(f_out, f_resp, s$data, s$totals, method = "mip"), "respondents")
  expect_error(ps_nmar(f_out, f_resp, s$data, s$totals, model = "respondents",
                       method = "calibration"), "respondents")
  d2 <- s$data
  d2$age[!s$R] <- NA
  expect_error(ps_nmar(f_out, f_resp, d2, s$totals[1], model = "respondents",
                       method = "mip"), "covariates of all nonrespondents")
  expect_error(ps_nmar(f_out, f_resp, s$data, s$totals, model = "respondents",
                       method = "mle"), "respondents")
})

test_that("infinite moments of 1/p are reported", {
  fam <- ns(".resp_family")(Gamma("log"), 30)
  mu <- c(1, 3, 9)
  expect_identical(fam$finite_ip(mu, log(4), -0.5, "logit"), c(TRUE, TRUE, FALSE))
  expect_identical(fam$finite_ip(mu, log(4), -0.5, "logit", 2), c(TRUE, TRUE, FALSE))
  expect_identical(fam$finite_ip(5, log(4), -0.5, "logit"), TRUE)
  expect_identical(fam$finite_ip(5, log(4), -0.5, "logit", 2), FALSE)
  g <- ns(".resp_family")(gaussian(), 30)
  expect_true(g$finite_ip(0, log(0.8), 1, "probit"))
  expect_false(g$finite_ip(0, log(0.8), 1, "probit", 2))
  r <- sim_resp("Gamma", 6000, gy = -0.75)
  expect_warning(f <- ps_nmar(y ~ v + z, ~ v, r$data, r$totals[1], model = "respondents",
                              family = Gamma("log"), imputation = "mean"),
                 "no finite variance")
  expect_lt(abs(f$estimates["Y2"] - mean(r$y)) / f$se["Y2_sandwich"], 4)
})
