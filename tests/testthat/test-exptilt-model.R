# method_exptilt(identification = "model"): no instrument

# Respondents from a GLM with a log or logit link, nonrespondents from the tilted
# distribution of the same family, so that both models of the fit are correct
model_data <- function(n, family, slope, g = 0.4) {
  x <- rnorm(n)
  eta <- (if (family == "poisson") 0.5 else 0) + slope * x
  K <- switch(family, poisson = exp(eta) * (exp(-g) - 1), Gamma = -2 * log(1 + g * exp(eta) / 2),
              binomial = log(plogis(-eta) + plogis(eta) * exp(-g)))
  r <- runif(n) < plogis(0.6 + 0.3 * x - K)
  y <- switch(family, poisson = rpois(n, exp(eta - g * !r)),
              Gamma = rgamma(n, 2, 2 / exp(eta) + g * !r),
              binomial = rbinom(n, 1, plogis(eta - g * !r)))
  data.frame(x, y = ifelse(r, y, NA), all = y)
}
fams <- list(poisson = poisson(), Gamma = Gamma("log"), binomial = binomial())
by_model <- function(family = "poisson", ...) {
  method_exptilt(family = fams[[family]], identification = "model", ...)
}

test_that("the estimates maximise the likelihood of the response indicators", {
  # closed forms of log E_1 exp(-g y) and of E_0(y | x)
  K <- list(poisson = function(e, g, k) exp(e) * (exp(-g) - 1),
            Gamma = function(e, g, k) -k * log(1 + g * exp(e) / k),
            binomial = function(e, g, k) log(plogis(-e) + plogis(e) * exp(-g)))
  m0 <- list(poisson = function(e, g, k) exp(e - g),
             Gamma = function(e, g, k) k / (k / exp(e) + g),
             binomial = function(e, g, k) plogis(e - g))
  for (k in names(fams)) {
    set.seed(4)
    d <- model_data(1500, k, if (k == "binomial") 2 else 0.8)
    fit <- suppressWarnings(nmar(y ~ x | x, d, method = by_model(k)))
    r <- !is.na(d$y)
    f1 <- glm(y ~ x, fams[[k]], d)
    e <- predict(f1, d)
    s <- mean(d$y[r] / fitted(f1) - 1 - log(d$y[r] / fitted(f1)))
    nu <- if (k == "Gamma") uniroot(function(v) log(v) - digamma(v) - s, c(0.1, 100),
                                    tol = 1e-12)$root
    ll <- function(b) {
      l <- b[1] + b[2] * d$x - K[[k]](e, b[3], nu)
      sum(plogis(ifelse(r, l, -l), log.p = TRUE))
    }
    b <- unname(coef(fit)[c("(Intercept)", "x", "y")])
    o <- optim(b + 0.02, ll, control = list(fnscale = -1, reltol = 1e-14, maxit = 2000))
    expect_equal(b, o$par, tolerance = 1e-3, info = k)
    expect_gte(ll(b), o$value - 1e-7)
    expect_equal(fit$y_hat, mean(ifelse(r, d$y, m0[[k]](e, b[3], nu))), tolerance = 1e-6,
                 info = k)
  }
})

test_that("standard errors are the derivatives with respect to the weights", {
  skip_if_not_installed("survey")
  # nmar() uses the expected and not the observed information: equal up to sampling error
  for (a in list(c("poisson", "logit"), c("poisson", "cloglog"))) {
    set.seed(5)
    n <- 240
    d <- model_data(n, a[1], 0.8)
    d$st <- rep(1:3, each = 80)
    d$w <- rep(c(1, 2, 3), each = 80)
    des <- survey::svydesign(~1, strata = ~st, weights = ~w, data = d)
    fit <- suppressWarnings(nmar(y ~ x | x, des, method = by_model(a[1], link = a[2],
                                                                   informative = TRUE)))
    expect_true(is.finite(fit$y_hat), info = a[1])
    o <- .as_ps(fit, "test", "exptilt")
    r <- !is.na(d$y)
    est <- function(w) {
      e <- o$d
      e$w <- e$m <- w[r]
      e$m0 <- w[!r]
      e$N <- sum(w)
      nr <- o$nr
      nr$w <- w[!r]
      xi <- unname(o$xi)
      phi <- e$fam$fit(e$X, e$y, e$m)$phi
      xi[seq_along(phi)] <- phi
      s <- .gamma_mip(xi, e, list(tol = 1e-11, maxit = 50))
      .tool_means(o, s$xi, e, nr)
    }
    u <- vapply(seq_len(n), function(i) {
      h <- 1e-4 * d$w[i]
      (est(replace(d$w, i, d$w[i] + h)) - est(replace(d$w, i, d$w[i] - h))) / (2 * h)
    }, 0) * d$w
    expect_equal(fit$se, sqrt(sum(tapply(u, d$st, var) * 80)), tolerance = 0.02, info = a[2])
  }
})

test_that("derivatives of the response probabilities given the covariates", {
  set.seed(6)
  x <- rnorm(80)
  X <- cbind("(Intercept)" = 1, x = x)
  r <- rep(c(TRUE, FALSE), c(50, 30))
  for (k in names(fams)) for (link in c("logit", "probit", "cloglog")) {
    y <- switch(k, poisson = rpois(50, 2), Gamma = rgamma(50, 3, 2), binomial = rep(0:1, 25))
    f <- .resp_family(fams[[k]], 40L)
    d <- list(X = X[r, ], V = X[r, ], y = y, w = rep(1, 50), P = 2L, D = f$D, Q = 2L,
              model = "respondents", link = .make_link(link), fam = f, X0 = X[!r, ],
              V0 = X[!r, ], m = runif(50), m0 = runif(30))
    xi <- c(0.3, 0.4, if (f$D) 1, 0.4, 0.2, 0.3)
    u <- cbind(X, x^2)
    s <- function(xi) colSums(.ml_m(d) * (r - .ml_terms(xi, d, X, X)$pi) * u)
    J <- .ml_jac(.ml_terms(xi, d, X, X), u, d, X, X, .ml_m(d), .split(xi, d)$disp)
    N <- vapply(seq_along(xi), function(j) {
      e <- replace(0 * xi, j, 1e-5)
      (s(xi + e) - s(xi - e)) / 2e-5
    }, numeric(3))
    expect_equal(J, unname(N), tolerance = 1e-6, info = paste(k, link))
  }
})

test_that("strong identification: the mean is close to the truth", {
  set.seed(7)
  d <- model_data(4000, "poisson", 0.9)
  fit <- nmar(y ~ x | x, d, method = by_model())
  expect_gt(fit$diagnostics$curvature, 30)
  expect_lt(abs(fit$y_hat - mean(d$all)), 3 * fit$se)
  # closer than the estimate for response at random
  mar <- mean(ifelse(is.na(d$y), predict(glm(y ~ x, poisson, d), d, type = "response"), d$y))
  expect_lt(abs(fit$y_hat - mean(d$all)), abs(mar - mean(d$all)))
  expect_output(print(fit), "Identified by the form of the models, F = ")
  expect_output(print(nmar_diagnostics(fit)), "not linear in the covariates")
})

test_that("models that are not identified are errors", {
  set.seed(8)
  d <- model_data(500, "poisson", 0.6)
  d$b <- rbinom(500, 1, 0.5)
  d$c <- rbinom(500, 1, 0.5)
  nid <- "E\\(y \\| x\\) must not be a linear function"
  expect_error(nmar(y ~ x | x, d, method = method_exptilt(identification = "model")), nid)
  expect_error(nmar(y ~ b | b, d, method = by_model()), nid)
  expect_error(nmar(y ~ b * c | b * c, d, method = by_model()), nid)
  expect_error(nmar(y ~ x | x, d, method = method_exptilt(family = poisson())),
               "identification = \"model\"")
  expect_error(nmar(y ~ x | x, d, method = method_calib()), "\\(instrument\\)\\.$")
  expect_error(by_model(score = "riddles"), "own equations")
  expect_error(by_model(expectation = "fractional"), "own equations")
  d$y <- d$y + 0.5
  expect_error(nmar(y ~ x | x, d, method = method_exptilt(family = "lognormal",
                                                          identification = "model")),
               "expected value of 1 / p is infinite")
})

test_that("weak identification: warnings, and a set also without an estimate", {
  set.seed(3)
  d <- model_data(1000, "Gamma", 0.3)
  expect_warning(fit <- nmar(y ~ x | x, d, method = by_model("Gamma")), "Weak identification")
  s <- nmar_weak_ci(fit)
  expect_identical(s$assume, "outcome")
  expect_identical(s$mean[[2]], Inf)
  expect_output(print(s), "Outcome model and response model together")
  # the set contains the estimate, where the statistic is almost zero
  g <- coef(fit)[["y"]]
  expect_true(any(s$gamma_y[, 1] < g & s$gamma_y[, 2] > g))

  set.seed(4)
  d <- data.frame(x = rnorm(300), y = rbinom(300, 1, 0.5))
  d$y[1:100] <- NA
  w <- testthat::capture_warnings(fit <- nmar(y ~ x | x, d, method = by_model("binomial")))
  expect_match(w, "The likelihood has no maximum", all = FALSE)
  expect_true(is.na(fit$y_hat))
  s <- nmar_weak_ci(fit)
  # no information: all shares between those with 0 and with 1 for every nonrespondent
  lim <- (sum(d$y, na.rm = TRUE) + c(0, 100)) / 300
  expect_true(s$mean[1, 1] < lim[1] && s$mean[1, 2] > lim[2])
  expect_true(all(is.infinite(s$gamma_y[1, ])))
})

test_that("the set has the right level with and without identification", {
  skip_on_cran()
  one <- function(slope, g) {
    d <- model_data(500, "binomial", slope, g)
    r <- !is.na(d$y)
    X <- cbind("(Intercept)" = 1, x = d$x)
    X1 <- X[r, ]
    X0 <- X[!r, ]
    o <- list(design = NULL, nr = list(
      n = sum(!r), rows = which(!r), X = X0, V = X0, w = rep(1, sum(!r)), cov_obs = TRUE,
      w_obs = TRUE), d = list(
        X = X1, V = X1, y = d$y[r], w = rep(1, sum(r)), rows = which(r), P = 2L, D = 0L, Q = 2L,
        N = 500, method = "mip", model = "respondents", link = .make_link("logit"),
        fam = .resp_family(binomial(), 20L), g = identity, el = FALSE, own = "(Intercept)",
        X0 = X0, V0 = X0, u = 0))
    s <- .ar_setup_outcome(o)
    p <- s$at(g, s$start)
    if (is.null(p)) c(NA, NA, NA) else c(p$AR, p$mean, p$se)
  }
  for (slope in c(0, 1.5)) {
    set.seed(9)
    r <- t(replicate(400, one(slope, 0.4)))
    r <- r[!is.na(r[, 1]), ]
    expect_gt(nrow(r), 385)
    z <- (r[, 2] - mean(r[, 2])) / r[, 3]
    expect_lt(abs(mean(r[, 1] < qchisq(0.95, 1)) - 0.95), 0.035)
    expect_lt(abs(sd(z) - 1), 0.12)              # standard error of the mean
    expect_lt(abs(cor(z, sqrt(r[, 1]))), 0.15)
  }
})

test_that("with an instrument: identification by both, and the set with the outcome model", {
  set.seed(10)
  n <- 1500
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  d$y <- rpois(n, exp(0.5 + 0.3 * d$x + 0.5 * d$z))
  mu <- mean(d$y)
  d$y[runif(n) > plogis(1.8 - 0.4 * d$y + 0.3 * d$x)] <- NA
  a <- nmar(y ~ x + z | x, d, method = method_exptilt(family = poisson()))
  b <- nmar(y ~ x + z | x, d, method = by_model())
  expect_output(print(b), "Instruments: z")
  expect_lt(abs(a$y_hat - b$y_hat), 3 * a$se)
  expect_lt(abs(b$y_hat - mu), 4 * b$se)
  s <- nmar_weak_ci(a, assume = "outcome")
  expect_true(s$mean[1, 1] < a$y_hat && a$y_hat < s$mean[1, 2])
  k <- nmar(y ~ x + z | x, d, method = method_calib())
  expect_error(nmar_weak_ci(k, assume = "outcome"), "method_exptilt")
})

test_that("the tools work with these fits", {
  set.seed(11)
  d <- model_data(1200, "poisson", 0.8)
  fit <- nmar(y ~ x | x, d, method = by_model())
  s <- nmar_select(fit)
  expect_equal(s$table["with y", "mean"], fit$y_hat, tolerance = 1e-3)
  expect_equal(mean(ifelse(is.na(d$y), predict(fit), d$y)), fit$y_hat, tolerance = 1e-8)
  expect_true(is.finite(nmar_bias(fit)$bias[[1]]))
  expect_error(nmar_sensitivity(fit), "No excluded covariate")
  set.seed(1)
  b <- nmar(y ~ x | x, d, method = by_model(bootstrap_reps = 30))
  expect_equal(b$y_hat, fit$y_hat)
  expect_lt(abs(log(b$se / fit$se)), 0.5)
})
