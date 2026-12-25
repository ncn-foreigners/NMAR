test_that("nmar_bias: estimates, invariance and components", {
  s <- sim_ps(2000, seed = 4)
  d <- s$data
  f <- ps_nmar(f_out, f_resp, d, s$totals, target = exp, imputation = "mean")
  b <- nmar_bias(f)
  # response-at-random estimate by direct calibration on all totals
  U <- model.matrix(~ gender + age + earners + hhsize + distB, d)
  R <- s$R
  h <- function(a) colSums(U[R, ] * (1 + exp(-drop(U[R, ] %*% a)))) - s$totals
  a <- numeric(6)
  for (i in 1:50) a <- a + solve(crossprod(U[R, ] * exp(-drop(U[R, ] %*% a)), U[R, ]), h(a))
  mar <- sum((1 + exp(-drop(U[R, ] %*% a))) * exp(s$ly[R])) / 2000
  expect_equal(b$estimates[1, 1], mar, tolerance = 1e-8)
  expect_equal(b$estimates[2, ], c(f$estimates[["Y1"]], f$se[["Y1_sandwich"]]),
               ignore_attr = TRUE)
  expect_equal(b$estimates[3, 1], mar - f$estimates[["Y1"]], tolerance = 1e-8)
  expect_equal(b$bias_ratio, b$estimates[3, 1] / b$estimates[1, 2])
  expect_output(print(b), "Relative bias")
  r <- nmar_bias(f, "response")
  expect_equal(r$adjust, c("(Intercept)", "gender", "hhsize", "distB"))
})

test_that("nmar_bias: totals of the sample and known totals agree", {
  s <- sim_resp("binomial", n = 3000, seed = 2)
  a <- list(y ~ v + z, ~ v, s$data, model = "respondents", family = binomial(),
            method = "mip", imputation = "mean", sampling = "fixed")
  f1 <- suppressMessages(do.call(ps_nmar, a))
  f2 <- do.call(ps_nmar, c(a, list(pop_totals = s$totals)))
  b1 <- nmar_bias(f1)
  b2 <- nmar_bias(f2)
  expect_equal(b1$estimates[, 1], b2$estimates[, 1], tolerance = 1e-8)
  expect_equal(b1$estimates[, 2], b2$estimates[, 2], tolerance = 1e-2)
  # element sampling design: similar standard errors
  f3 <- do.call(ps_nmar, c(a, list(pop_totals = s$totals, cluster = 1:3000)))
  expect_equal(nmar_bias(f3)$estimates[3, 2], b2$estimates[3, 2], tolerance = .15)
})

test_that("grouped tests for binary and count outcomes", {
  s <- sim_resp("binomial", n = 2000, seed = 2)
  f <- ps_nmar(y ~ v + z, ~ v, s$data, s$totals, model = "respondents",
               family = binomial(), imputation = "mean")
  g <- nmar_gof(f, B = 39, seed = 1)
  m <- glm(y ~ v + z, binomial, s$data)
  mu <- fitted(m)
  cl <- cut(mu, quantile(mu, 0:10 / 10), include.lowest = TRUE)
  O <- tapply(m$y, cl, sum)
  E <- tapply(mu, cl, sum)
  n <- tapply(mu, cl, length)
  expect_equal(g$statistic[["HL"]], sum((O - E)^2 / (E * (1 - E / n))), tolerance = 1e-6)
  expect_equal(g$chisq[["df"]], 8)
  expect_output(print(g), "chi-squared with 8 df")
  # misspecified mean
  d <- s$data
  set.seed(1)
  i <- s$R
  d$y[i] <- rbinom(sum(i), 1, plogis(-1 + d$z[i] + d$z[i]^2))
  bad <- ps_nmar(y ~ v + z, ~ v, d, s$totals, model = "respondents",
                 family = binomial(), method = "mip", imputation = "mean")
  expect_lt(abs(bad$coefficients$response[["y"]]), 1)    # a solution, not a limit
  expect_lt(nmar_gof(bad, B = 39, seed = 1)$chisq[["p.value"]], 1e-6)
  p <- sim_resp("poisson", n = 1500, seed = 2)
  h <- nmar_gof(ps_nmar(y ~ v + z, ~ v, p$data, p$totals, model = "respondents",
                      family = poisson(), imputation = "mean"), B = 39, seed = 1)
  expect_named(h$statistic, c("HL", "Dispersion"))
  expect_null(h$chisq)
})

test_that("design-based grouped test", {
  s <- sim_resp("binomial", n = 3000, seed = 2)
  a <- list(y ~ v + z, ~ v, s$data, s$totals, model = "respondents",
            family = binomial(), imputation = "mean")
  g <- nmar_gof(do.call(ps_nmar, c(a, list(cluster = rep(1:150, 20)))))
  expect_equal(g$df, 9)
  expect_gt(g$p.value[["Wald"]], 1e-3)
  expect_output(print(g), "design-based variance")
  expect_error(nmar_gof(do.call(ps_nmar, c(a, list(cluster = rep(1:6, 500))))), "Too few PSUs")
  # derivative of the group totals, sample route
  p <- sim_ps(900, seed = 5)
  f <- ps_nmar(f_out, f_resp, transform(p$data, w = 3), 3 * p$totals, weights = "w",
               informative = TRUE, imputation = "mean")
  d <- f$d
  x <- unname(f$xi)
  k <- ns(".kernel")(x, d)
  m1 <- rowSums(k$W1 * k$Y)
  cv <- function(K) rowSums(k$W1 * (k$Y - m1) * K)
  E <- k$Y - k$mu
  r1 <- d$link$r1(k$E)
  sg <- ns(".split")(x, d)$sigma
  J <- colSums(cbind(d$X * cv(E) / sg^2, cv(E^2) / sg^2, d$V * cv(r1), cv(r1 * k$Y)))
  N <- ns(".num_jac")(function(z) {
    q <- ns(".kernel")(z, d)
    sum(q$W1 * q$Y)
  }, x, typ = d$typ)
  expect_equal(unname(J), drop(N), tolerance = 1e-7)
})
