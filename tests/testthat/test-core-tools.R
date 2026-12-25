test_that("diagnostics: F, J and its degrees of freedom", {
  s <- sim_ps(3000, seed = 4)
  fit <- ps_nmar(f_out, f_resp, s$data, s$totals)
  dg <- nmar_diagnostics(fit)
  expect_equal(dg$J$df, 1)
  expect_gt(dg$first_stage$F, 10)
  expect_setequal(dg$first_stage$instruments, c("age", "earners"))
  expect_equal(dg$weights[["max_share"]], max(weights(fit)) / fit$N)
  expect_output(print(dg), "First-stage F")
  # J is invariant to linear transformations of the calibration variables
  d2 <- transform(s$data, earners = 10 * earners - age)
  t2 <- s$totals
  t2["earners"] <- 10 * t2["earners"] - t2["age"]
  dg2 <- nmar_diagnostics(ps_nmar(f_out, f_resp, d2, t2))
  expect_equal(dg2$J$J, dg$J$J, tolerance = 1e-5)
  # just identified: nothing to test
  j <- nmar_diagnostics(ps_nmar(ly ~ gender + age + hhsize + distB, f_resp, s$data,
                              s$totals))$J
  expect_true(is.na(j$J) && j$df == 0)
})

test_that("J detects a covariate wrongly excluded from the response model", {
  s <- sim_ps(6000, seed = 6)
  p <- plogis(1.2 - 0.8 * (s$ly - 7.9) + 1.2 * (s$data$earners - 1.8))
  set.seed(1)
  s$data$ly <- ifelse(runif(6000) < p, s$ly, NA)
  expect_lt(nmar_diagnostics(ps_nmar(f_out, f_resp, s$data, s$totals))$J$p.value, 0.01)
})

test_that("design-based standard errors", {
  s <- sim_ps(1200)
  d <- s$data
  d$w <- 20
  d$psu <- rep(1:60, each = 20)
  d$str <- rep(1:6, each = 200)
  tot <- s$totals * 20
  a <- ps_nmar(f_out, f_resp, d, tot, weights = "w", strata = "str", cluster = "psu",
               imputation = "mean")
  b <- ps_nmar(f_out, f_resp, d, tot, weights = "w", imputation = "mean")
  expect_equal(a$estimates, b$estimates)
  # units are independent here, so both approximations are of similar size
  expect_true(all(abs(log(a$se[1:3] / b$se[1:3])) < 0.35))
  expect_equal(a$design$n_psu, 60)
  expect_output(print(summary(a)), "60 PSUs, 6 strata")
  # element sampling in one stratum: between-element variance
  e <- ps_nmar(f_out, f_resp, d, tot, weights = "w", cluster = seq_len(1200),
               imputation = "mean")
  expect_true(all(abs(log(e$se[1:3] / b$se[1:3])) < 0.1))
  expect_warning(ps_nmar(f_out, f_resp, d, tot, weights = "w", cluster = "psu",
                         strata = ifelse(d$psu == 1, 99, d$str)), "single PSU")
  j <- nmar_diagnostics(a)$J
  expect_equal(j$p.value, pf(j$J * 54 / (54 * 1), 1, 54, lower.tail = FALSE))
})

test_that("weights, predict, confint, residuals, nobs", {
  s <- sim_ps(1000)
  fit <- ps_nmar(f_out, f_resp, s$data, s$totals, target = exp, imputation = "mean")
  w <- weights(fit)
  expect_equal(sum(w * exp(s$data$ly[s$R])) / 1000, unname(fit$estimates["Y1"]))
  X <- model.matrix(~ gender + hhsize + distB, s$data)[s$R, ]
  expect_equal(colSums(X * w), s$totals[colnames(X)], tolerance = 1e-8)
  expect_length(weights(fit, full = TRUE), 1000)
  expect_equal(unname(weights(fit, "sampling") * weights(fit, "response")), unname(w))
  p0 <- predict(fit)
  y2 <- (sum(exp(s$data$ly[s$R])) + sum(p0[!s$R])) / 1000
  expect_equal(y2, unname(fit$estimates["Y2"]))
  # population = mixture; for the sample model it is the log-normal mean
  mu <- drop(model.matrix(~ gender + age + earners + hhsize + distB, s$data) %*%
               fit$coefficients$outcome)
  expect_equal(predict(fit, type = "population"),
               unname(exp(mu + fit$coefficients$sigma^2 / 2)), tolerance = 1e-8)
  nd <- s$data[1:3, ]
  nd$age[2] <- NA
  pr <- predict(fit, nd, "response")
  expect_true(is.na(pr[2]) && all(pr[c(1, 3)] > 0 & pr[c(1, 3)] < 1))
  expect_equal(pr[1], predict(fit, type = "response")[1])
  ci <- confint(fit)
  expect_equal(dim(ci), c(length(coef(fit)), 2L))
  expect_equal(rowMeans(confint(fit, "means")), fit$estimates[1:3])
  expect_error(confint(fit, "nope"), "Unknown")
  expect_equal(nobs(fit), sum(s$R))
  expect_lt(abs(mean(residuals(fit))), 1e-8)
  u <- residuals(fit, "pit")
  expect_true(all(u >= 0 & u <= 1))
  expect_output(print(summary(fit)), "Population mean")
  expect_output(print(fit), "Estimate")
})

test_that("predict handles factors in new data", {
  s <- sim_ps(900)
  s$data$dist <- factor(sample(c("a", "b", "c"), 900, TRUE))
  tot <- colSums(model.matrix(~ gender + age + hhsize + dist, s$data))
  f <- ps_nmar(ly ~ gender + age + hhsize + dist, ~ hhsize, s$data, tot)
  expect_equal(predict(f, s$data[5, ]), predict(f)[5])
})

test_that("bootstrap, imputation and goodness of fit", {
  s <- sim_ps(700)
  fit <- ps_nmar(f_out, f_resp, s$data, s$totals, target = exp, seed = 1)
  for (ty in c("conditional", "unconditional")) {
    b <- nmar_boot(fit, B = 6, type = ty, seed = 1)
    expect_equal(b$n_ok + b$n_failed, 6)
    expect_true(all(is.finite(b$se)))
    expect_output(print(b), "Parametric bootstrap")
  }
  expect_named(b$se_err, c("Y1", "Y2", "Y3", "Y1_PK"))
  g <- nmar_gof(fit, B = 6, seed = 1)
  expect_named(g$p.value, c("KS", "CM", "AD", "C3", "C4"))
  expect_true(all(g$p.value > 0 & g$p.value <= 1))
  expect_output(print(g), "Goodness")
  im <- nmar_impute(fit, M = 2, seed = 1)
  expect_equal(nrow(im), 2 * sum(!s$R))
  expect_true(all(im$row %in% which(!s$R)))
  i2 <- nmar_impute(fit, M = 2, covariates = "impute", seed = 1)
  expect_true(all(i2$donor_row %in% which(s$R)) && all(i2$y > 0))
  for (f in c("gaussian", "Gamma", "poisson")) {
    r <- sim_resp(f, 1200)
    ft <- ps_nmar(y ~ v + z, ~ v, r$data, r$totals, model = "respondents",
                  family = if (f == "Gamma") Gamma("log") else f, seed = 1)
    expect_true(all(is.finite(nmar_boot(ft, B = 4, type = "unconditional", seed = 1)$se)))
    if (f != "poisson") expect_named(nmar_gof(ft, B = 4, seed = 1)$p.value, c("KS", "CM", "AD"))
  }
  m <- ps_nmar(y ~ v + z, ~ v, r$data, r$totals[1], model = "respondents",
               family = poisson, seed = 1)
  expect_identical(m$method, "mip")
  expect_true(all(is.finite(nmar_boot(m, B = 4, type = "unconditional", seed = 1)$se)))
  expect_error(nmar_boot(m, B = 4), "not available")
})
