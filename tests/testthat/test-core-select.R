test_that("likelihood agrees with direct maximisation in tractable cases", {
  skip_on_cran() # slow
  s <- sim_resp("gaussian", n = 1500, seed = 2)
  d <- s$data
  R <- s$R
  f <- ps_nmar(y ~ v + z, ~ v, d, s$totals, model = "respondents", imputation = "mean")
  q <- nmar_select(f, mar = ~ v, y = ~ v + y, all = ~ v + z)
  lm1 <- as.numeric(logLik(lm(y ~ v + z, d)))
  ll <- function(m) as.numeric(logLik(glm(m, binomial, data.frame(d, R)))) + lm1
  expect_equal(q$table["mar", "logLik"], ll(R ~ v), tolerance = 1e-9)
  expect_equal(q$table["all", "logLik"], ll(R ~ v + z), tolerance = 1e-9)
  # one excluded covariate: the model with y has the same maximum ...
  expect_equal(q$table["y", "logLik"], q$table["all", "logLik"], tolerance = 1e-9)
  # ... but not the same mean
  expect_gt(abs(q$table["y", "mean"] - q$table["all", "mean"]), .02)
  t <- q$tests
  expect_equal(nrow(t), 2)
  expect_equal(t$LR[1], 2 * (ll(R ~ v + z) - ll(R ~ v)), tolerance = 1e-6)
  expect_equal(t$p.value[1], pchisq(t$LR[1], 1, lower.tail = FALSE))
  expect_equal(q$table$AIC, -2 * q$table$logLik + 2 * (4 + c(2, 3, 3)))
  expect_output(print(q), "exclusion restriction")
})

test_that("scores of the observed likelihood", {
  num <- ns(".num_jac")
  chk <- function(f, dat) {
    b <- ns(".sel_base")(f, 40L)
    n <- b$n
    B <- function(y) cbind(1, dat$v, y, y^2)
    Bn <- do.call(rbind, lapply(seq_len(b$K), function(k) B(b$Y[, k])))
    m <- seq(.5, 1.5, length.out = n)
    x <- c(b$th0, .3, .2, -.3, .02) + .01
    ev <- function(z) ns(".sel_eval")(z, b, B(b$y)[b$R, ], Bn, m)
    g <- drop(num(function(z) sum(ev(z)$l), x))
    expect_lt(max(abs(g - colSums(ev(x)$S)) / (1 + abs(g))), 1e-6)
    l <- ns(".sel_eval")(x, b, B(b$y)[b$R, ], Bn, m, FALSE)
    for (last in list(NULL, l)) {
      expect_equal(ns(".sel_eval")(x, b, B(b$y)[b$R, ], Bn, m, "sum", last)$g,
                   colSums(ev(x)$S), tolerance = 1e-12)
    }
  }
  for (fam in c("gaussian", "binomial", "poisson", "Gamma")) {
    s <- sim_resp(fam, n = 400, seed = 1)
    lk <- c(gaussian = "identity", binomial = "logit", poisson = "log", Gamma = "log")
    f <- suppressWarnings(ps_nmar(y ~ v + z, ~ v, s$data, s$totals,
      model = "respondents", imputation = "mean", family = get(fam)(link = lk[[fam]])))
    chk(f, s$data)
  }
  s <- sim_resp("gaussian", n = 400, seed = 1)
  chk(ps_nmar(y ~ v + z, ~ v, s$data, s$totals, imputation = "mean", link = "cloglog"),
      s$data)
})

test_that("defaults, transformed outcomes, designs and errors", {
  skip_on_cran() # slow
  s <- sim_resp("gaussian", n = 800, gy = -.8, seed = 5)
  d <- s$data
  f <- ps_nmar(y ~ v + z, ~ v, d, s$totals, imputation = "mean")
  q <- nmar_select(f)
  expect_equal(rownames(q$table), c("without y", "with y", "with y, y^2"))
  expect_equal(nrow(q$tests), 3)
  expect_equal(which.min(q$table$BIC), 2)
  d$ey <- exp(d$y)
  g <- ps_nmar(log(ey) ~ v + z, ~ v, d, s$totals, imputation = "mean")
  expect_equal(nmar_select(g)$table$logLik, q$table$logLik, tolerance = 1e-8)
  expect_equal(nmar_select(g, ~ v + .y)$table$logLik, q$table$logLik[2], tolerance = 1e-8)
  # design: same likelihood, corrected tests, BIC relative to the largest model
  h <- ps_nmar(y ~ v + z, ~ v, d, s$totals, imputation = "mean", cluster = rep(1:80, 10))
  k <- nmar_select(h)
  expect_equal(k$table$logLik, q$table$logLik)
  expect_true(all(is.finite(k$table$BIC)) && k$table$BIC[3] == 0)
  expect_true(all(k$tests$scale > 0) && all(is.finite(k$tests$p.value)))
  # independent units: the correction is close to 1
  h$design <- NULL
  expect_equal(k$tests$scale[1], 1, tolerance = .5)
  expect_error(nmar_select(f, data = d[1:10, ]), "supply `data`")
  expect_error(nmar_select(f, ~ 0 + v), "intercept")
  d$z[is.na(d$y)] <- NA
  expect_error(nmar_select(ps_nmar(y ~ v + z, ~ v, d, s$totals, imputation = "mean")),
               "covariates of all sampled units")
})
