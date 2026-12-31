# With the imputation term unless stated otherwise: these means equal the core's
nf <- function(..., imputation = TRUE) NMAR:::nmar_fit(..., method = "selection",
                                                       imputation = imputation)
fm <- function(...) NMAR:::fit_mean(...)

# Normal outcome in the full sample; x2 is the instrument.
sel_data <- function(n = 1200, seed = 3, gy = -.6, F = plogis, a = 1.2) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + .5 * x1 + .8 * x2 + rnorm(n)
  r <- runif(n) < F(a + .3 * x1 + gy * y)
  data.frame(y = ifelse(r, y, NA), x1, x2, z = x2 + y + rnorm(n), r = as.numeric(r),
             w = 2 + 4 * pnorm(x1 + rnorm(n)), h = rep(1:4, length.out = n))
}
core <- function(...) suppressMessages(NMAR:::ps_nmar(..., model = "sample",
  method = "calibration", imputation = "mean"))

test_that("calibration equals the core: coefficients, variances and means", {
  skip_on_cran() # slow
  d <- sel_data()
  tot <- c("(Intercept)" = 4800, x1 = 60, x2 = -50)
  for (T0 in list(tot, "sample")) for (v in c("finite", "superpopulation")) {
    a <- nf(r ~ y + x1, d, calib = ~ x2 + x1, outcome = y ~ x1 + x2, totals = T0,
            weights = "w", variance = v)
    p <- core(y ~ x1 + x2, ~x1, d, pop_totals = T0, weights = "w",
              sampling = if (v == "finite") "fixed" else "wr")
    i <- c("resp:(Intercept)", "resp:y", "resp:x1")
    expect_equal(unname(coef(a)), unname(coef(p)[i]), tolerance = 1e-8)
    expect_equal(unname(a$vcov), unname(p$vcov[i, i]), tolerance = 1e-7)
    expect_equal(unname(a$outcome$coefficients), unname(coef(p)[1:4]),
                 tolerance = 1e-8)
    expect_equal(unlist(fm(a, ~y)), c(mean = p$estimates[["Y2"]],
                                      se = p$se[["Y2_sandwich"]]), tolerance = 1e-8)
    expect_match(a$y_mean, "Y2")
    # any other variable: weights w / p; the outcome itself gives Y1 of the core
    b <- nf(r ~ y + x1, d, calib = ~ x2 + x1, outcome = y ~ x1 + x2, totals = T0,
            weights = "w", variance = v, imputation = FALSE)
    m <- fm(b, ~ y + z)
    expect_equal(m["y", "mean"], p$estimates[["Y1"]], tolerance = 1e-8)
    # with totals of the sample the core does not centre y, which changes the
    # variance estimate slightly (and more if the mean is far from zero)
    expect_equal(m["y", "se"], p$se[["Y1_sandwich"]],
                 tolerance = if (is.numeric(T0)) 1e-7 else 0.01)
    expect_equal(m["z", "mean"], sum(b$weights * d$z[d$r == 1]) / sum(b$weights))
    expect_equal(fm(a, ~z), m["z", ])
  }
})

test_that("calibration does not need the nonrespondents' covariates", {
  d <- sel_data()
  tot <- colSums(cbind("(Intercept)" = 1, d[c("x1", "x2")]))
  a <- nf(r ~ x1 + y, d, calib = ~ x1 + x2, outcome = y ~ x1 + x2, totals = tot)
  d0 <- d
  d0[d$r == 0, c("x1", "x2")] <- NA
  b <- nf(r ~ x1 + y, d0, calib = ~ x1 + x2, outcome = y ~ x1 + x2, totals = tot)
  expect_equal(coef(a), coef(b), tolerance = 1e-8)
  p <- core(y ~ x1 + x2, ~x1, d0, pop_totals = tot)
  expect_equal(unlist(fm(b, ~y)), c(mean = p$estimates[["Y3"]],
                                    se = p$se[["Y3_sandwich"]]), tolerance = 1e-8)
  expect_match(b$y_mean, "Y3")
})

test_that("calibration with a design or another family equals the core", {
  d <- sel_data()
  set.seed(1)
  b <- rbinom(nrow(d), 1, plogis(.5 * d$x1 + d$x2))
  d$r <- as.numeric(runif(nrow(d)) < pnorm(.8 + .3 * d$x1 - .7 * b))
  d$b <- ifelse(d$r == 1, b, NA)
  a <- nf(r ~ x1 + b, d, calib = ~ x1 + x2, outcome = b ~ x1 + x2, link = "probit",
          family = binomial(), weights = "w")
  p <- core(b ~ x1 + x2, ~x1, d, pop_totals = "sample", weights = "w",
            family = binomial(), link = "probit", sampling = "fixed")
  expect_true(a$converged && p$converged)
  expect_equal(unname(coef(a)), unname(p$coefficients$response),
               tolerance = 1e-8)
  expect_equal(unlist(fm(a, ~b), use.names = FALSE),
               c(p$estimates[["Y2"]], p$se[["Y2_sandwich"]]), tolerance = 1e-7)
  skip_if_not_installed("survey")
  d <- sel_data()
  des <- survey::svydesign(ids = ~1, strata = ~h, weights = ~w, data = d)
  a <- nf(r ~ x1 + y, des, calib = ~ x1 + x2, outcome = y ~ x1 + x2,
          informative = TRUE)
  p <- core(y ~ x1 + x2, ~x1, des, pop_totals = "sample", informative = TRUE)
  expect_true(a$converged && p$converged)
  expect_equal(unlist(fm(a, ~y), use.names = FALSE),
               c(p$estimates[["Y2"]], p$se[["Y2_sandwich"]]), tolerance = 1e-7)
})

test_that("weights that do not add up to N: the weighted mean is used", {
  # Y2 divides the weighted sum over the sample by N: 0.01 instead of 1 here
  d <- sel_data()
  tot <- 100 * colSums(cbind("(Intercept)" = 1, d[c("x1", "x2")]))
  lk <- function(...) nf(r ~ x1 + y, d, calib = ~ x1 + x2, outcome = y ~ x1 + x2,
                         totals = tot, ...)
  expect_warning(a <- lk(), "weights of the sample add up to 1200, N is 120000")
  expect_match(a$y_mean, "Y1")
  expect_equal(fm(a, ~y), fm(lk(imputation = FALSE), ~y))
  expect_equal(fm(a, ~y)$mean, 1, tolerance = .1)
})

test_that("calibration names the totals that are missing", {
  d <- sel_data(400)
  expect_error(nf(r ~ x1 + y, d, calib = ~x2, outcome = y ~ x1 + x2),
               "not identified")
  tot <- c("(Intercept)" = 400, x1 = 0, x2 = 0, z = 400)
  expect_error(nf(r ~ x1 + y, d, calib = ~ x2 + z, outcome = y ~ x1 + x2,
                  totals = tot), "missing: x1")
  expect_error(nf(r ~ x1 + y, d, calib = ~ x1 + z, outcome = y ~ x1 + x2,
                  totals = tot), "not in the response model \\(x2\\)")
  expect_error(nf(r ~ x1 + y, d, outcome = y ~ x1 + x2), "calib")
  expect_error(nf(r ~ x1 + y, d, calib = ~ x1 + x2), "needs `outcome`")
})

test_that("means do not depend on the origin and scale of the outcome", {
  d <- sel_data()
  d$y2 <- 1000 + 50 * d$y
  for (im in c(TRUE, FALSE)) {
    a <- fm(nf(r ~ x1 + y, d, calib = ~ x1 + x2, outcome = y ~ x1 + x2,
               weights = "w", imputation = im), ~y)
    b <- fm(nf(r ~ x1 + y2, d, calib = ~ x1 + x2, outcome = y2 ~ x1 + x2,
               weights = "w", imputation = im), ~y2)
    expect_equal(b$mean, 1000 + 50 * a$mean, tolerance = 1e-8)
    expect_equal(b$se, 50 * a$se, tolerance = 1e-6)
  }
})

test_that("calibration without a solution gives NA and a warning", {
  set.seed(2)
  n <- 60
  x <- rnorm(n)
  y <- rnorm(n)
  r <- rep(c(TRUE, FALSE), n / 2)
  x[!r] <- x[!r] + 1.2
  d <- data.frame(y = ifelse(r, y, NA), x, r)
  expect_warning(a <- nf(r ~ y, d, calib = ~x, outcome = y ~ x), "not solved")
  expect_false(a$converged)
  expect_true(all(is.na(coef(a))) && is.na(fm(a, ~y)$mean))
})

# ---- Full likelihood -----------------------------------------------------

ps <- function(x) get(x, envir = asNamespace("NMAR"))
# Internal design of the likelihood estimators.
lik_design <- function(f, d, outcome, link = "logit", family = gaussian(),
                       heckman = FALSE, weights = NULL) {
  x <- ps(".fit_input")(f, d, NULL, outcome, NULL, weights, link, family, NULL)
  ps(".sel_lik_design")(x, ps("ps_control")(), TRUE, heckman)$d
}
# log-likelihood by numerical integration, written from the definition
direct_ll <- function(d, y, X, V, mean, logf, F, gv, gy, range = c(-Inf, Inf)) {
  R <- !is.na(y)
  mu <- mean(drop(X))
  a <- drop(V %*% gv)
  p1 <- function(i) if (is.null(range)) sum(exp(logf(0:400, mu[i])) *
                                              F(a[i] + gy * (0:400))) else
    integrate(function(t) exp(logf(t, mu[i])) * F(a[i] + gy * t), range[1], range[2],
              rel.tol = 1e-11, subdivisions = 1000L)$value
  sum((logf(y, mu) + log(F(a + gy * y)))[R]) +
    sum(log(1 - vapply(which(!R), p1, 0)))
}

test_that("the closed form and the quadrature equal numerical integration", {
  d <- sel_data(60)
  X <- cbind(1, d$x1, d$x2)
  V <- cbind(1, d$x1)
  b <- c(.8, .4, .9)
  gv <- c(.7, .2)
  cll <- function(e) -expm1(-exp(e))
  for (gy in c(-1.4, .3)) for (l in c("probit", "logit", "cloglog")) {
    F <- switch(l, probit = pnorm, logit = plogis, cloglog = cll)
    D <- lik_design(r ~ x1 + y, d, y ~ x1 + x2, l)
    v <- ps(".sel_lik")(c(b, log(1.2), gv, gy), D)$ll
    o <- direct_ll(d, d$y, X %*% b, V, identity,
                   function(t, m) dnorm(t, m, 1.2, log = TRUE), F, gv, gy)
    expect_equal(v, o, tolerance = 1e-9)
    if (l == "probit") {                         # quadrature of the same model
      D$closed <- FALSE
      expect_equal(ps(".sel_lik")(c(b, log(1.2), gv, gy), D)$ll, o, tolerance = 1e-9)
    }
  }
  # other families
  set.seed(5)
  mu <- exp(drop(X %*% c(.5, .2, .3)))
  R <- d$r == 1
  d$cnt <- ifelse(R, rpois(60, mu), NA)
  D <- lik_design(r ~ x1 + cnt, d, cnt ~ x1 + x2, "logit", poisson())
  expect_equal(ps(".sel_lik")(c(.5, .2, .3, gv, -.4), D)$ll,
               direct_ll(d, d$cnt, X %*% c(.5, .2, .3), V, exp,
                         function(t, m) dpois(t, m, log = TRUE), plogis, gv, -.4,
                         NULL), tolerance = 1e-9)
  d$gam <- ifelse(R, rgamma(60, 3, 3 / mu), NA)
  D <- lik_design(r ~ x1 + gam, d, gam ~ x1 + x2, "logit", Gamma("log"))
  expect_equal(ps(".sel_lik")(c(.5, .2, .3, log(3), gv, -.4), D)$ll,
               direct_ll(d, d$gam, X %*% c(.5, .2, .3), V, exp, function(t, m)
                 dgamma(t, 3, 3 / m, log = TRUE), plogis, gv, -.4, c(0, Inf)),
               tolerance = 1e-8)
})

test_that("gradient and Hessian equal numerical derivatives", {
  d <- sel_data(150)
  set.seed(5)
  R <- d$r == 1
  mu <- exp(.5 + .2 * d$x1 + .3 * d$x2)
  d$cnt <- ifelse(R, rpois(150, mu), NA)
  d$gam <- ifelse(R, rgamma(150, 3, 3 / mu), NA)
  d$bin <- ifelse(R, rbinom(150, 1, plogis(mu - 1.5)), NA)
  b <- c(.6, .3, .4)
  g <- c(.7, .2, -.6)
  o <- y ~ x1 + x2
  cs <- list(
    list(lik_design(r ~ x1 + y, d, o, "probit", weights = "w"), c(b, .2, g)),
    list(lik_design(r ~ x1 + y, d, o, "logit", weights = "w"), c(b, .2, g)),
    list(lik_design(r ~ x1 + y, d, o, "cloglog"), c(b, .2, g)),
    list(lik_design(r ~ x1 + y, d, o, "probit", heckman = TRUE), c(b, .2, g)),
    list(lik_design(r ~ x1 + bin, d, bin ~ x1 + x2, "probit", binomial()), c(b, g)),
    list(lik_design(r ~ x1 + cnt, d, cnt ~ x1 + x2, "logit", poisson()), c(b, g)),
    list(lik_design(r ~ x1 + gam, d, gam ~ x1 + x2, "logit", Gamma("log")),
         c(b, 1, g)))
  for (k in cs) {
    v <- ps(".sel_lik")(k[[2L]], k[[1L]])
    num <- function(what) ps(".num_jac")(
      function(x) ps(".sel_lik")(x, k[[1L]])[[what]], k[[2L]], rel = 1e-5)
    expect_equal(v$g, drop(num("ll")), tolerance = 1e-6)
    expect_equal(v$H, num("g"), tolerance = 1e-6)
    expect_equal(v$g, colSums(v$S) + colSums(v$S0), tolerance = 1e-10)
    expect_equal(ps(".sel_lik")(k[[2L]], k[[1L]], deriv = FALSE), v["ll"])
  }
})

test_that("the likelihood works for distribution objects", {
  skip_on_cran() # slow
  skip_if_not_installed("distributions3")
  set.seed(6)
  n <- 400
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- rnbinom(n, mu = exp(.6 + .2 * x1 + .4 * x2), size = 2)
  r <- as.numeric(runif(n) < plogis(1.2 + .3 * x1 - .4 * y))
  d <- data.frame(y = ifelse(r == 1, y, NA), x1, x2, r)
  nb <- ps("nmar_family")(function(mu, size)
    distributions3::NegativeBinomial(mu = mu, size = size), link = "log")
  D <- lik_design(r ~ x1 + y, d, y ~ x1 + x2, "logit", nb)
  z <- c(.5, .2, .3, .7, 1, .2, -.3)
  v <- ps(".sel_lik")(z, D)
  expect_equal(v$g, drop(ps(".num_jac")(function(x) ps(".sel_lik")(x, D)$ll, z,
                                        rel = 1e-5)), tolerance = 1e-5)
  a <- nf(r ~ x1 + y, d, outcome = y ~ x1 + x2, family = nb,
          estimator = "likelihood", control = ps("ps_control")(multistart = FALSE))
  se <- sqrt(diag(a$vcov))
  expect_true(all(abs(coef(a) - c(1.2, .3, -.4)) < 3 * se) && all(se < .5))
  expect_lt(abs(fm(a, ~y)$mean - mean(y)), 3 * fm(a, ~y)$se)
})

test_that("the estimate is the highest maximum of a likelihood written directly", {
  d <- sel_data(800, F = pnorm, a = .8, gy = -.5)
  R <- d$r == 1
  X <- cbind(1, d$x1, d$x2)
  V <- cbind(1, d$x1)
  ll <- function(t) {
    m <- drop(X %*% t[1:3])
    s <- exp(t[4])
    e <- drop(V %*% t[5:6])
    -sum((dnorm(d$y, m, s, log = TRUE) + pnorm(e + t[7] * d$y, log.p = TRUE))[R]) -
      sum(pnorm(-(e + t[7] * m) / sqrt(1 + t[7]^2 * s^2), log.p = TRUE)[!R])
  }
  o <- lapply(c(-1, -.3, .5), function(g) optim(c(1, .5, .8, 0, .5, 0, g), ll,
    method = "BFGS", control = list(reltol = 1e-15, maxit = 2000)))
  o <- o[[which.min(vapply(o, `[[`, 0, "value"))]]
  a <- nf(r ~ y + x1, d, outcome = y ~ x1 + x2, link = "probit",
          estimator = "likelihood")
  expect_equal(a$logLik, -o$value, tolerance = 1e-9)
  expect_equal(unname(coef(a)), o$par[c(5, 7, 6)], tolerance = 1e-4)
  expect_equal(unname(a$outcome$coefficients), o$par[1:4], tolerance = 1e-4)
})

# Stacked estimating equations of the likelihood and the mean with the imputation
# term, differentiated numerically: influence values of the estimates.
influence_values <- function(a, d, F, w = rep(1, nrow(d))) {
  R <- d$r == 1
  X <- cbind(1, d$x1, d$x2)
  V <- cbind(1, d$x1)
  y <- ifelse(R, d$y, 0)
  gh <- ps(".gh_normal")(60L)
  li <- function(t) {
    m <- drop(X %*% t[1:3])
    s <- exp(t[4])
    e <- drop(V %*% t[5:6])
    Y <- outer(m, s * gh$z, `+`)
    W <- rep(gh$w, each = length(m)) * (1 - F(e + t[7] * Y))
    list(l = ifelse(R, dnorm(y, m, s, log = TRUE) + log(F(e + t[7] * y)),
                    log(rowSums(W))), m0 = rowSums(W * Y) / rowSums(W))
  }
  t0 <- unname(c(a$outcome$coefficients, coef(a)))
  S <- numDeriv::jacobian(function(t) li(t)$l, t0)
  H <- numDeriv::hessian(function(t) sum(w * li(t)$l), t0)
  g <- function(t) ifelse(R, y, li(t)$m0)
  mu <- sum(w * g(t0)) / sum(w)
  D <- numDeriv::grad(function(t) sum(w * g(t)), t0)
  list(mean = mu, mu = w * (g(t0) - mu - drop(S %*% solve(H, D))) / sum(w),
       xi = -w * S %*% solve(H))
}

test_that("standard errors equal those of numerically stacked equations", {
  skip_if_not_installed("numDeriv")
  d <- sel_data(500)
  a <- nf(r ~ x1 + y, d, outcome = y ~ x1 + x2, estimator = "likelihood")
  i <- influence_values(a, d, plogis)
  m <- fm(a, ~y)
  expect_equal(m$mean, i$mean, tolerance = 1e-7)
  expect_equal(m$se, sqrt(sum(i$mu^2)), tolerance = 1e-5)
  expect_equal(unname(a$vcov), crossprod(i$xi)[5:7, 5:7], tolerance = 1e-5)
  skip_if_not_installed("survey")
  d$cl <- rep(1:100, each = 5)
  des <- survey::svydesign(ids = ~cl, strata = NULL, weights = ~w, data = d)
  a <- nf(r ~ x1 + y, des, outcome = y ~ x1 + x2, estimator = "likelihood")
  i <- influence_values(a, d, plogis, d$w)
  tot <- survey::svytotal(cbind(i$mu, i$xi) / d$w, des)
  expect_equal(fm(a, ~y)$mean, i$mean, tolerance = 1e-7)
  expect_equal(fm(a, ~y)$se, unname(survey::SE(tot)[1]), tolerance = 1e-5)
  expect_equal(unname(a$vcov), unname(vcov(tot)[6:8, 6:8]), tolerance = 1e-5)
})

test_that("likelihood: origin and scale of the outcome do not matter", {
  d <- sel_data()
  d$y2 <- 1000 + 50 * d$y
  for (l in c("logit", "probit")) {
    a <- nf(r ~ x1 + y, d, outcome = y ~ x1 + x2, estimator = "likelihood",
            link = l, weights = "w")
    b <- nf(r ~ x1 + y2, d, outcome = y2 ~ x1 + x2, estimator = "likelihood",
            link = l, weights = "w")
    expect_equal(coef(b)[["y2"]], coef(a)[["y"]] / 50, tolerance = 1e-6)
    expect_equal(fm(b, ~y2)$mean, 1000 + 50 * fm(a, ~y)$mean, tolerance = 1e-8)
    expect_equal(fm(b, ~y2)$se, 50 * fm(a, ~y)$se, tolerance = 1e-5)
    expect_equal(fm(b, ~z), fm(a, ~z), tolerance = 1e-6)
  }
})

test_that("the likelihood needs covariates and weights of all units", {
  d <- sel_data(600)
  lk <- function(d, ...) nf(r ~ x1 + y, d, outcome = y ~ x1 + x2,
                            estimator = "likelihood", ...)
  d0 <- d
  d0$x2[d$r == 0][3] <- NA
  expect_error(lk(d0), "covariates of all nonrespondents.*x2")
  expect_error(lk(d, calib = ~x1 + x2), "not used")
  expect_error(lk(d[d$r == 1, ], totals = c("(Intercept)" = 600)),
               "no nonrespondents")
  d0 <- d
  d0$w[d$r == 0] <- NA
  expect_error(lk(d0, weights = "w", totals = c("(Intercept)" = 3000)),
               "weights of all")
})

test_that("models that are not identified are errors or give NA", {
  d <- sel_data(600)
  expect_error(nf(r ~ x1 + x2 + y, d, outcome = y ~ x1 + x2,
                  estimator = "likelihood"), "not identified: both models")
  # An instrument that is unrelated to outcome and response: the likelihood is flat
  d <- data.frame(b = rep(c(0, 1, NA), c(30, 40, 30)), r = rep(1:0, c(70, 30)))
  d <- rbind(cbind(d, x = 0), cbind(d, x = 1))
  expect_warning(expect_warning(
    a <- nf(r ~ b, d, outcome = b ~ x, family = binomial(),
            estimator = "likelihood"), "flat"), "not solved")
  expect_false(a$converged)
  expect_true(is.na(fm(a, ~b)$mean))
})

# ---- Heckman's model -----------------------------------------------------

# Selection R = 1 if .4 + .5 x1 + .8 w + u > 0 with corr(e, u) = rho; the outcome
# model has x1 and, if x2 = TRUE, x2, which is not in the selection equation.
heck_data <- function(n = 1000, seed = 7, rho = -.6) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  v <- rnorm(n)
  e <- rnorm(n)
  u <- rho * e + sqrt(1 - rho^2) * rnorm(n)
  r <- .4 + .5 * x1 + .8 * v + u > 0
  y <- 1 + .5 * x1 + .8 * x2 + 1.5 * e
  data.frame(y = ifelse(r, y, NA), x1, x2, v, r = as.numeric(r))
}
# Textbook log-likelihood of units, parameters (b, log(sigma), g, rho)
heck_ll <- function(t, y, X, V) {
  P <- ncol(X)
  s <- exp(t[P + 1])
  e <- (y - drop(X %*% t[1:P])) / s
  g <- drop(V %*% t[P + 1 + seq_len(ncol(V))])
  rho <- t[length(t)]
  ifelse(is.na(y), pnorm(-g, log.p = TRUE),
         dnorm(e, log = TRUE) - log(s) +
           pnorm((g + rho * e) / sqrt(1 - rho^2), log.p = TRUE))
}
hk <- function(f, d, o, ...) nf(f, d, outcome = o, link = "probit",
                                estimator = "heckman", ...)

test_that("Heckman's model equals the textbook likelihood, estimates and errors", {
  skip_if_not_installed("numDeriv")
  d <- heck_data()
  X <- cbind(1, d$x1, d$x2)
  V <- cbind(1, d$x1, d$v)
  a <- hk(r ~ x1 + v + y, d, y ~ x1 + x2)
  s <- lm(y ~ x1 + x2, d)
  st <- c(coef(s), log(sigma(s)),
          coef(glm(r ~ x1 + v, binomial("probit"), d)), 0)
  f <- function(t) if (abs(t[8]) >= 1) 1e10 else -sum(heck_ll(t, d$y, X, V))
  o <- optim(st, f, method = "BFGS", control = list(reltol = 1e-15, maxit = 5000))
  t0 <- unname(c(a$outcome$coefficients, a$heckman$estimate[1:4]))
  expect_equal(a$logLik, -o$value, tolerance = 1e-9)
  expect_equal(t0, unname(o$par), tolerance = 1e-4)
  expect_equal(a$heckman["sigma", "estimate"], exp(t0[4]))
  # sandwich in the textbook parameters
  S <- numDeriv::jacobian(function(t) heck_ll(t, d$y, X, V), t0)
  Hi <- solve(numDeriv::hessian(function(t) sum(heck_ll(t, d$y, X, V)), t0))
  se <- sqrt(diag(Hi %*% crossprod(S) %*% Hi))
  expect_equal(a$heckman$se[1:4], se[5:8], tolerance = 1e-5)
  expect_equal(unname(sqrt(diag(a$outcome$vcov))), se[1:4], tolerance = 1e-5)
  # P(R = 1 | y, z) of the respondents
  R <- d$r == 1
  e <- (d$y - X %*% t0[1:3])[R] / exp(t0[4])
  p <- pnorm((drop(V %*% t0[5:7])[R] + t0[8] * e) / sqrt(1 - t0[8]^2))
  expect_equal(unname(a$weights), 1 / p, tolerance = 1e-8)
  # mean of the outcome: E(y | R = 0, z) by the formula of the truncated normal
  g <- drop(V %*% t0[5:7])
  m0 <- drop(X %*% t0[1:3]) - t0[8] * exp(t0[4]) * dnorm(g) / pnorm(-g)
  g1 <- function(t) {
    g <- drop(V %*% t[5:7])
    ifelse(R, d$y, drop(X %*% t[1:3]) - t[8] * exp(t[4]) * dnorm(g) / pnorm(-g))
  }
  m <- fm(a, ~y)
  expect_equal(m$mean, mean(ifelse(R, d$y, m0)), tolerance = 1e-7)
  D <- numDeriv::grad(function(t) mean(g1(t)), t0)
  inf <- (g1(t0) - m$mean) / nrow(d) - drop(S %*% Hi %*% D)
  expect_equal(m$se, sqrt(sum(inf^2)), tolerance = 1e-5)
})

test_that("Heckman's model is the likelihood model only if x is in the span of v", {
  d <- heck_data()
  lk <- function(f, o) nf(f, d, outcome = o, link = "probit",
                          estimator = "likelihood")
  a <- lk(r ~ x1 + x2 + v + y, y ~ x1 + x2)
  b <- hk(r ~ x1 + x2 + v + y, d, y ~ x1 + x2)
  expect_equal(a$logLik, b$logLik, tolerance = 1e-10)
  expect_equal(fm(a, ~ y + x2), fm(b, ~ y + x2), tolerance = 1e-6)
  expect_equal(coef(a)[["y"]], coef(b)[["y"]], tolerance = 1e-5)
  # coefficients of v: gamma_v - gamma_y beta
  gx <- -coef(b)[["y"]] * c(b$outcome$coefficients[1:3], 0)
  expect_equal(coef(a)[1:4], coef(b)[1:4] + gx, tolerance = 1e-5)
  expect_equal(a$outcome, b$outcome, tolerance = 1e-5)
  # x2 only in the outcome model: two different models
  a <- suppressWarnings(lk(r ~ x1 + v + y, y ~ x1 + x2))
  b <- hk(r ~ x1 + v + y, d, y ~ x1 + x2)
  expect_gt(b$logLik - a$logLik, 5)
})

test_that("Heckman's model needs a normal outcome, probit and an instrument", {
  d <- heck_data(500)
  expect_error(nf(r ~ x1 + v + y, d, outcome = y ~ x1, estimator = "heckman"),
               "probit")
  d$b <- as.numeric(d$y > 1)
  expect_error(hk(r ~ x1 + v + b, d, b ~ x1, family = binomial()), "normal outcome")
  # x2 is an instrument for "likelihood", not for "heckman"
  expect_error(hk(r ~ x1 + y, d, y ~ x1 + x2), "not identified.*outside `outcome`")
  a <- nf(r ~ x1 + y, d, outcome = y ~ x1 + x2, link = "probit",
          estimator = "likelihood")
  expect_identical(a$instruments, "x2")
})

test_that("a likelihood without a finite maximum gives NA and says why", {
  small <- function(seed) {
    set.seed(seed)
    x <- rnorm(60)
    y <- 1 + .5 * x + rnorm(60)
    r <- runif(60) < pnorm(.5 - .5 * y)
    data.frame(y = ifelse(r, y, NA), x, r = as.numeric(r))
  }
  lk <- function(seed) nf(r ~ y, small(seed), outcome = y ~ x, link = "probit",
                          estimator = "likelihood")
  expect_warning(expect_warning(a <- lk(56), "no finite maximum"), "not solved")
  expect_null(a$roots)
  expect_true(all(is.na(coef(a))) && is.na(fm(a, ~y)$mean))
  # two maxima: both are reported, the highest first, and it is the estimate
  expect_warning(a <- lk(47), "2 local maxima")
  expect_gt(a$roots[1, "logLik"], a$roots[2, "logLik"])
  expect_equal(a$roots[1, 1:2], coef(a))
  # a local maximum is reported, but not used if the likelihood is higher elsewhere
  a <- suppressWarnings(lk(20))
  expect_false(a$converged)
  expect_identical(nrow(a$roots), 1L)
})

test_that("weighted means without a finite variance give a warning", {
  d <- sel_data(1500, F = pnorm, a = 2, gy = -1.4)
  a <- nf(r ~ x1 + y, d, outcome = y ~ x1 + x2, link = "probit",
          estimator = "likelihood")
  expect_warning(fm(a, ~z), "no finite variance")
  expect_silent(fm(a, ~y))
})

test_that("likelihood: origin and scale of the covariates do not matter", {
  d <- heck_data()                               # y given x1 is normal as well
  d$u1 <- 5 - d$x1 / 1000
  d$u2 <- 1e6 + d$v
  for (e in c("likelihood", "heckman")) {
    lk <- function(f, o) nf(f, d, outcome = o, link = "probit", estimator = e)
    a <- lk(r ~ x1 + v + y, y ~ x1)
    b <- expect_silent(lk(r ~ u1 + u2 + y, y ~ u1))
    expect_equal(b$logLik, a$logLik, tolerance = 1e-10)
    expect_equal(coef(b)[["y"]], coef(a)[["y"]], tolerance = 1e-5)
    expect_equal(coef(b)[["u1"]], -1000 * coef(a)[["x1"]], tolerance = 1e-5)
    expect_equal(b$vcov["u1", "u1"], 1e6 * a$vcov["x1", "x1"], tolerance = 1e-5)
    expect_equal(fm(b, ~ y + x2), fm(a, ~ y + x2), tolerance = 1e-5)
  }
  d <- sel_data(600)
  d$u2 <- 1e6 + d$x2
  a <- expect_silent(nf(r ~ x1 + y, d, outcome = y ~ x1 + u2,
                        estimator = "likelihood"))
  expect_identical(a$instruments, "u2")
})

test_that("the weighted mean is the default, imputation an option", {
  d <- sel_data()
  f <- function(...) NMAR:::nmar_fit(r ~ x1 + y, d, outcome = y ~ x1 + x2,
                                     calib = ~ x1 + x2, method = "selection", ...)
  a <- f()
  expect_match(a$y_mean, "^Y1")
  expect_equal(fm(a, ~y)$mean, weighted.mean(d$y[d$r == 1], a$weights))
  expect_match(f(imputation = TRUE)$y_mean, "^Y2")
})
