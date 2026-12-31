# "riddles" unless stated otherwise: it equals the core for all families
nf <- function(..., score = "riddles") NMAR:::nmar_fit(..., score = score)
fm <- function(...) NMAR:::fit_mean(...)
psr <- function(..., imputation = "mean") suppressMessages(NMAR:::ps_nmar(
  ..., model = "respondents", method = "mip", imputation = imputation))

# Data of sim_resp() (helper-core-sim.R): f_R from a family, logistic response
tilt_data <- function(family, n = 1500, seed = 1) {
  d <- sim_resp(family, n = n, seed = seed)$data
  set.seed(seed + 100)
  d$r <- as.numeric(!is.na(d$y))
  d$w <- runif(n, 2, 6)
  d$h <- rep(1:5, length.out = n)
  d
}

# Coefficients of ps_nmar() in the order of nmar_fit(r ~ y + v).
expect_same_fit <- function(a, p, tol = 1e-6) {
  i <- grep("^resp:", rownames(p$vcov))[c(1, 3, 2)]
  expect_equal(unname(coef(a)), unname(p$xi[i]), tolerance = tol)
  expect_equal(unname(a$vcov), unname(p$vcov[i, i]), tolerance = 10 * tol)
  m <- fm(a, ~y)
  expect_equal(m$mean, unname(p$estimates["Y2"]), tolerance = tol)
  expect_equal(m$se, unname(p$se["Y2_sandwich"]), tolerance = 10 * tol)
}

# ---- Riddles, Kim and Im: the mean-score equations of the core -----------

test_that("the riddles score equals the core of psnmar for four families", {
  skip_on_cran() # slow
  for (f in c("gaussian", "binomial", "poisson", "Gamma")) {
    d <- tilt_data(f)
    fam <- if (f == "Gamma") Gamma("log") else get(f)()
    a <- nf(r ~ y + v, d, outcome = y ~ v + z, method = "exptilt", family = fam)
    p <- psr(y ~ v + z, ~v, d, family = fam)
    expect_true(a$converged)
    expect_identical(names(coef(a)), c("(Intercept)", "y", "v"))
    expect_same_fit(a, p)
  }
})

test_that("weights, both variances, informative sampling and other links", {
  skip_on_cran() # slow
  d <- tilt_data("gaussian")
  o <- y ~ v + z
  p <- psr(o, ~v, d, weights = "w")
  expect_same_fit(nf(r ~ y + v, d, outcome = o, method = "exptilt", weights = "w"), p)
  p <- psr(o, ~v, d, weights = "w", sampling = "wr")
  expect_same_fit(nf(r ~ y + v, d, outcome = o, method = "exptilt", weights = "w",
                     variance = "superpopulation"), p)
  p <- psr(o, ~v, d, weights = "w", informative = TRUE)
  expect_same_fit(nf(r ~ y + v, d, outcome = o, method = "exptilt", weights = "w",
                     informative = TRUE), p)
  p <- psr(o, ~v, d, sampling = "fixed")
  expect_same_fit(nf(r ~ y + v, d, outcome = o, method = "exptilt",
                     variance = "finite"), p)
  p <- psr(o, ~v, d, weights = "w", pop_totals = c("(Intercept)" = 6100))
  expect_same_fit(nf(r ~ y + v, d, outcome = o, method = "exptilt", weights = "w",
                     totals = c("(Intercept)" = 6100)), p)
  for (l in c("probit", "cloglog")) {
    p <- psr(o, ~v, d, link = l)
    expect_same_fit(nf(r ~ y + v, d, outcome = o, method = "exptilt", link = l), p)
  }
})

test_that("survey designs, with and without a finite population correction", {
  skip_on_cran() # slow
  skip_if_not_installed("survey")
  d <- tilt_data("gaussian")
  d$fpc <- 600
  for (fpc in list(NULL, ~fpc)) {
    des <- survey::svydesign(ids = ~1, strata = ~h, weights = ~w, data = d,
                             fpc = fpc)
    a <- nf(r ~ y + v, des, outcome = y ~ v + z, method = "exptilt")
    expect_same_fit(a, psr(y ~ v + z, ~v, des))
  }
})

test_that("a transformed outcome is modelled and averaged on its own scale", {
  d <- tilt_data("gaussian")
  d$inc <- exp(d$y)
  a <- nf(r ~ v + log(inc), d, outcome = log(inc) ~ v + z, method = "exptilt")
  b <- nf(r ~ v + y, d, outcome = y ~ v + z, method = "exptilt")
  expect_equal(unname(coef(a)), unname(coef(b)), tolerance = 1e-8)
  expect_equal(fm(a, ~log(inc))$mean, fm(b, ~y)$mean, tolerance = 1e-8)
  # other variables: weighted by w / p
  R <- d$r == 1
  p <- plogis(cbind(1, d$v, d$y)[R, ] %*% coef(b))
  expect_equal(fm(b, ~inc)$mean, sum(d$inc[R] / p) / sum(1 / p), tolerance = 1e-8)
})

# ---- input ---------------------------------------------------------------

test_that("covariates and weights of nonrespondents are needed", {
  d <- tilt_data("gaussian")
  i <- which(d$r == 0)[3]
  e <- replace(d, "z", list(replace(d$z, i, NA)))
  expect_error(nf(r ~ y + v, e, outcome = y ~ v + z, method = "exptilt"),
               "covariates of all nonrespondents.*z")
  e <- replace(d, "v", list(replace(d$v, i, NA)))
  expect_error(nf(r ~ y + v, e, outcome = y ~ z, method = "exptilt"),
               "covariates of all nonrespondents.*v")
  e <- replace(d, "w", list(replace(d$w, i, NA)))
  expect_error(nf(r ~ y + v, e, outcome = y ~ v + z, method = "exptilt", weights = "w",
                  totals = c("(Intercept)" = 6100)), "weights of all nonrespondents")
  expect_error(nf(r ~ y + v, d[d$r == 1, ], outcome = y ~ v + z, method = "exptilt",
                  totals = c("(Intercept)" = 6100)), "no nonrespondents")
})

test_that("models without an instrument are errors, instruments are reported", {
  d <- tilt_data("gaussian")
  expect_error(nf(r ~ y + v, d, outcome = y ~ v, method = "exptilt"),
               "no covariate outside the response model")
  expect_error(nf(r ~ y + v, d, outcome = y ~ I(1 - v), method = "exptilt"),
               "no covariate outside the response model")
  expect_error(nf(r ~ y + v, d, method = "exptilt"), "needs `outcome`")
  a <- nf(r ~ y + v, d, outcome = y ~ v + z + I(z^2), method = "exptilt")
  expect_identical(a$instruments, c("z", "I(z^2)"))
})

test_that("other input errors are clear", {
  d <- tilt_data("gaussian")
  expect_error(nf(r ~ y + v, d, calib = ~ v + z, outcome = y ~ v + z,
                  method = "exptilt"), "`calib` is not used")
  expect_error(nf(r ~ y + v, d, outcome = y ~ v + z, method = "exptilt",
                  family = binomial()), "0/1")
  d$b <- factor(d$y > 2)
  expect_error(nf(r ~ b + v, d, outcome = b ~ v + z, method = "exptilt"), "numeric")
  d$g <- factor(ifelse(d$r == 0 & d$z > 1, "c", ifelse(d$v == 1, "a", "b")))
  expect_error(nf(r ~ y + g, d, outcome = y ~ z, method = "exptilt"),
               "gc: categories without respondents must be merged")
})

# ---- solutions -----------------------------------------------------------

# y has a normal or skewed error with mean zero and SD 0.8; E(y) = 1.
skew_data <- function(n, seed, err = c("normal", "right", "left")) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  e <- switch(match.arg(err), normal = rnorm(n, 0, 0.8), right = 0.8 * (rexp(n) - 1),
              left = -0.8 * (rexp(n) - 1))
  y <- 1 + 0.5 * x1 + 0.8 * x2 + e
  r <- runif(n) < plogis(0.9 + 0.3 * x1 - 0.5 * y)
  data.frame(y = ifelse(r, y, NA), x1, x2, r = as.numeric(r))
}

test_that("equations that only vanish at infinity give NA and a warning", {
  skip_on_cran() # slow
  # Here ps_nmar() stops at gamma_y = -11 with Y2 = 5.04 as if it had converged;
  # the mean is 1.01.
  d <- skew_data(500, 79, "left")
  expect_warning(a <- nf(r ~ x1 + y, d, outcome = y ~ x1 + x2, method = "exptilt"),
                 "not solved")
  expect_false(a$converged)
  expect_true(all(is.na(coef(a))) && all(is.na(a$vcov)))
  expect_true(all(is.na(unlist(fm(a, ~ y + x1)))))
})

test_that("a solution that explains response badly is not used", {
  d <- tilt_data("gaussian")
  a <- nf(r ~ y + v, d, outcome = y ~ v + z, method = "exptilt", link = "cloglog")
  expect_gt(nrow(a$roots), 1)                    # others are listed ...
  expect_equal(unname(a$roots[1, 1:3]), unname(coef(a)))
  bad <- a$roots[nrow(a$roots), ]
  expect_lt(bad[["loglik"]], a$roots[1, "loglik"] - 1000)
  # ... and one that is the only solution found is refused
  x <- NMAR:::.fit_input(r ~ y + v, d, NULL, y ~ v + z, NULL, NULL, "cloglog",
                         gaussian(), NULL)
  o <- NMAR:::.tilt_design(x, NMAR:::ps_control(), FALSE)
  xi <- c(o$d$fam$fit(o$d$X, o$d$y)$phi, 0, 0, 0)
  s <- NMAR:::.tilt_roots(rbind(bad[c(1, 3, 2)]), xi, o$d, NMAR:::ps_control(),
                          NMAR:::.gamma_mip)
  expect_identical(nrow(s), 1L)
  out <- list(coefficients = coef(a), converged = FALSE, d = o$d)
  expect_warning(b <- NMAR:::.tilt_choose(out, s, xi, o$pos), "worse than a const")
  expect_false(b$converged)
  # two solutions that agree with the response indicators: a warning
  s2 <- rbind(s, s)
  s2[, 4] <- a$roots[1, "loglik"] - c(0, 1)
  expect_warning(b <- NMAR:::.tilt_choose(out, s2, xi, o$pos), "have 2 solutions")
  expect_true(b$converged)
})

test_that("a limit for infinite coefficients is not a solution", {
  # Binary outcome, gamma_y -> -Inf and P(R = 1 | y = 0) -> 1: the equations hold
  # in the limit, and a solver stops at about -23.
  d <- tilt_data("binomial", n = 500, seed = 2)
  x <- NMAR:::.fit_input(r ~ v + y, d, NULL, y ~ v + z, NULL, NULL, "logit",
                         binomial(), NULL)
  o <- NMAR:::.tilt_design(x, NMAR:::ps_control(), FALSE)
  xi <- c(o$d$fam$fit(o$d$X, o$d$y)$phi, 0, 0, 0)
  g <- c(16, 0, -16)
  s <- NMAR:::.gamma_mip(replace(xi, 4:6, g), o$d, NMAR:::ps_control())
  expect_lt(s$xi[6], -18)
  expect_false(s$conv)
  s <- NMAR:::.tilt_roots(rbind(g), xi, o$d, NMAR:::ps_control(), NMAR:::.gamma_mip)
  expect_identical(nrow(s), 0L)
})

test_that("a separated outcome model gives NA and a warning", {
  d <- tilt_data("binomial")
  d$q <- ifelse(d$r == 1 & d$y == 1, 1, -1) + rnorm(nrow(d), 0, 0.01)
  expect_warning(expect_warning(
    a <- nf(r ~ y + v, d, outcome = y ~ v + q, method = "exptilt", family = binomial()),
    "Separation"), "not solved")
  expect_true(all(is.na(coef(a))))
})

# ---- Morikawa and Kim ----------------------------------------------------

# Internal design object for the efficient score.
mk_design <- function(d, informative = FALSE, family = gaussian(), weights = NULL) {
  x <- NMAR:::.fit_input(r ~ x1 + y, d, NULL, y ~ x1 + x2, NULL, weights, "logit",
                         family, NULL)
  o <- NMAR:::.tilt_design(x, NMAR:::ps_control(), informative)
  o$d$score <- NMAR:::.mk_score
  o
}

test_that("the efficient score equals the reference code", {
  for (err in c("normal", "right")) {
    d <- skew_data(1500, 4, err)
    a <- nf(r ~ x1 + y, d, outcome = y ~ x1 + x2, method = "exptilt",
            score = "morikawa")
    b <- tilt_ref(d, "y", ~ x1 + x2, ~x1)
    expect_equal(unname(coef(a)), unname(b$coef), tolerance = 1e-6)
    m <- fm(a, ~y)
    expect_equal(m$mean, b$mean, tolerance = 1e-7)
    # the reference leaves out the estimation of f_1, of smaller order
    expect_equal(m$se, b$se, tolerance = 0.01)
    # weighted by 1 / p, as for any variable that is not the modelled outcome
    d$u <- d$y
    a <- nf(r ~ x1 + y, d, outcome = y ~ x1 + x2, method = "exptilt",
            score = "morikawa")
    expect_equal(fm(a, ~u)$mean, b$mean_weighted, tolerance = 1e-7)
  }
  # with weights in both models, as in the reference
  set.seed(1)
  d$w <- runif(nrow(d), 2, 6)
  a <- nf(r ~ x1 + y, d, outcome = y ~ x1 + x2, method = "exptilt", weights = "w",
          score = "morikawa", informative = TRUE, variance = "superpopulation")
  b <- tilt_ref(d, "y", ~ x1 + x2, ~x1, w = d$w)
  expect_equal(unname(coef(a)), unname(b$coef), tolerance = 1e-6)
  expect_equal(fm(a, ~y)$mean, b$mean, tolerance = 1e-7)
  expect_equal(fm(a, ~y)$se, b$se, tolerance = 0.01)
})

test_that("closed forms of the efficient score agree with numerical integration", {
  d <- mk_design(skew_data(300, 1))$d
  xi <- c(0.9, 0.4, 0.7, log(0.9), 0.8, 0.2, -0.7)
  k <- NMAR:::.mk_terms(xi, d, unname(d$X0), unname(d$V0))
  for (i in 1:3) {
    mu <- sum(d$X0[i, ] * xi[1:3])
    e <- function(y) sum(d$V0[i, ] * xi[5:6]) + xi[7] * y
    f <- function(h) integrate(function(y) dnorm(y, mu, 0.9) * h(y), mu - 12,
                               mu + 12, rel.tol = 1e-11)$value
    O <- function(y) exp(-e(y))
    den <- f(function(y) O(y) * (1 + O(y)))      # E_1(O / p)
    expect_equal(k$k[i], f(O) / den, tolerance = 1e-8)
    expect_equal(k$k[i] * k$h[i], f(function(y) y * O(y)) / den, tolerance = 1e-8)
    expect_equal(k$Ey[i], f(function(y) y * O(y) * (1 + O(y))) / den,
                 tolerance = 1e-8)
  }
})

test_that("derivatives for the efficient score agree with numerical ones", {
  for (fam in list(gaussian(), gaussian("log"))) {
    d0 <- skew_data(400, 3)
    d0$y <- d0$y + (fam$link == "log") * 5
    d0$w <- runif(400, 1, 3)
    o <- mk_design(d0, TRUE, family = fam, weights = "w")
    xi <- if (fam$link == "log") c(1.7, 0.1, 0.1, -0.1, 3, 0.2, -0.4) else
      c(0.9, 0.4, 0.7, -0.1, 0.8, 0.2, -0.7)
    eq <- function(x) {
      q <- NMAR:::.q_mip(x, o$d)
      colSums(q$R) + colSums(q$Rc)
    }
    expect_equal(NMAR:::.jac_mip(xi, o$d), NMAR:::.num_jac(eq, xi),
                 tolerance = 1e-6)
    expect_equal(NMAR:::.jac_mip(xi, o$d, TRUE), NMAR:::.jac_mip(xi, o$d)[, 5:7])
    fn <- NMAR:::.mk_equations(xi, o$d)
    expect_equal(fn$jac(xi[5:7]), NMAR:::.num_jac(fn$fn, xi[5:7]), tolerance = 1e-6)
    n <- o$d$N
    est <- function(x) NMAR:::.row_mk(x, o$d, o$nr)$est * n
    expect_equal(NMAR:::.row_mk(xi, o$d, o$nr)$D, drop(NMAR:::.num_jac(est, xi)),
                 tolerance = 1e-6)
  }
})

test_that("derivatives of the riddles score, and the kept kernel is that of xi", {
  d0 <- skew_data(400, 3)
  d0$w <- runif(400, 1, 3)
  d <- mk_design(d0, TRUE, weights = "w")$d
  d$score <- NULL
  xi <- c(0.9, 0.4, 0.7, -0.1, 0.8, 0.2, -0.7)
  for (link in c("logit", "probit", "cloglog")) {
    d$link <- NMAR:::.make_link(link)
    d$memo <- NULL
    eq <- function(x, d) {
      q <- NMAR:::.q_mip(x, d)
      colSums(q$R) + colSums(q$Rc)
    }
    expect_equal(NMAR:::.jac_mip(xi, d), NMAR:::.num_jac(function(x) eq(x, d), xi),
                 tolerance = 1e-6)
    m <- d
    m$memo <- new.env()
    for (x in list(xi, xi + 0.01, xi)) {
      expect_identical(eq(x, m), eq(x, d))
      expect_identical(NMAR:::.jac_mip(x, m), NMAR:::.jac_mip(x, d))
    }
  }
})

test_that("the efficient score needs a normal outcome and a logit link", {
  d <- tilt_data("gaussian")
  expect_error(nf(r ~ y + v, d, outcome = y ~ v + z, method = "exptilt",
                  link = "probit", score = "morikawa"), "normal outcome.*logit")
  d <- tilt_data("binomial")
  expect_error(nf(r ~ y + v, d, outcome = y ~ v + z, method = "exptilt",
                  family = binomial(), score = "morikawa"), "normal outcome.*logit")
})

test_that("a sample with absurd estimates of the reference code gives NA", {
  d <- skew_data(500, 366, "right")
  b <- tilt_ref(d, "y", ~ x1 + x2, ~x1)
  expect_true(b$converged && abs(b$mean) > 1e6)
  expect_warning(a <- nf(r ~ x1 + y, d, outcome = y ~ x1 + x2, method = "exptilt",
                         score = "morikawa"), "not solved")
  expect_true(is.na(fm(a, ~y)$mean))
  # with a solution next to that of the default score the estimate is regular
  d <- skew_data(500, 13, "left")
  expect_lt(tilt_ref(d, "y", ~ x1 + x2, ~x1)$mean, -100)
  a <- nf(r ~ x1 + y, d, outcome = y ~ x1 + x2, method = "exptilt", score = "morikawa")
  expect_equal(fm(a, ~y)$mean, 1, tolerance = 0.1)
})

# ---- both scores ---------------------------------------------------------

test_that("means do not depend on the origin and scale of the outcome", {
  d <- skew_data(800, 5)
  d$y2 <- 100 + 1000 * d$y
  for (s in c("riddles", "morikawa")) {
    a <- nf(r ~ x1 + y, d, outcome = y ~ x1 + x2, method = "exptilt", score = s)
    b <- nf(r ~ x1 + y2, d, outcome = y2 ~ x1 + x2, method = "exptilt", score = s)
    ma <- fm(a, ~ y + x2)
    mb <- fm(b, ~ y2 + x2)
    expect_equal(mb$mean, c(100, 0) + c(1000, 1) * ma$mean, tolerance = 1e-6)
    expect_equal(mb$se, c(1000, 1) * ma$se, tolerance = 1e-5)
    expect_equal(coef(b)[["y2"]], coef(a)[["y"]] / 1000, tolerance = 1e-6)
  }
})

test_that("a small residual variance makes the mean of the outcome precise", {
  set.seed(1)
  n <- 1000
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + 0.5 * x1 + 0.8 * x2 + rnorm(n, 0, 0.05)
  r <- runif(n) < plogis(0.9 + 0.3 * x1 - 0.5 * y)
  d <- data.frame(y = ifelse(r, y, NA), x1, x2, r)
  d$u <- d$y                                     # not known to be the outcome
  for (s in c("riddles", "morikawa")) {
    a <- nf(r ~ x1 + y, d, outcome = y ~ x1 + x2, method = "exptilt", score = s,
            variance = "finite")
    m <- fm(a, ~ y + u)
    expect_equal(m["y", "mean"], mean(y), tolerance = 0.01)
    expect_lt(m["y", "se"], m["u", "se"] / 3)
  }
})

test_that("designs and superpopulation variances agree for both scores", {
  skip_if_not_installed("survey")
  d <- skew_data(600, 7)
  set.seed(7)
  d$w <- runif(600, 2, 6)
  des <- survey::svydesign(ids = ~1, weights = ~w, data = d)
  for (s in c("riddles", "morikawa")) {
    a <- nf(r ~ x1 + y, des, outcome = y ~ x1 + x2, method = "exptilt", score = s)
    b <- nf(r ~ x1 + y, d, outcome = y ~ x1 + x2, method = "exptilt", score = s,
            weights = "w", variance = "superpopulation")
    ma <- fm(a, ~ y + x2)
    mb <- fm(b, ~ y + x2)
    expect_equal(ma$mean, mb$mean, tolerance = 1e-10)
    expect_equal(ma$se, mb$se * sqrt(600 / 599), tolerance = 1e-8)
    expect_equal(a$vcov, b$vcov * 600 / 599, tolerance = 1e-8)
  }
})

test_that("finite population: the term for nonrespondents of other variables", {
  skip_on_cran() # slow
  # For the outcome under another name E_0 is known, so the variance of its
  # weighted mean can be computed with the row of the core without that term.
  d <- skew_data(4000, 8)
  d$u <- d$y
  for (s in c("riddles", "morikawa")) {
    a <- nf(r ~ x1 + y, d, outcome = y ~ x1 + x2, method = "exptilt", score = s,
            variance = "finite")
    m <- fm(a, ~u)
    k <- a$d
    xi <- unname(a$xi)
    k$g <- function(y) y - m$mean
    m0 <- NMAR:::.mom_Rc(xi, k, a$nr$X, a$nr$V)$m0
    r <- NMAR:::.row_Y1(xi, k, a$nr, a$weights, m0)
    v <- NMAR:::.row_var(a$parts, r, k, a$nr, NULL)
    expect_equal(m$se, sqrt(v) / sum(a$weights), tolerance = 0.02)
  }
})

test_that("skewed errors do not make the efficient score refuse a good solution", {
  skip_on_cran() # slow
  # The normal model gives the wrong level of P(R = 1 | z) here, and as it is that
  # probability explains response worse than a constant rate.
  set.seed(1)
  n <- 6000
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + 0.1 * x1 + 0.3 * x2 - (rexp(n) - 1)
  r <- runif(n) < plogis(2 - 1.5 * y)
  d <- data.frame(y = ifelse(r, y, NA), x1, x2, r)
  a <- nf(r ~ x1 + y, d, outcome = y ~ x1 + x2, method = "exptilt", score = "morikawa")
  expect_equal(fm(a, ~y)$mean, mean(y), tolerance = 0.02)
  xi <- unname(a$xi)
  l <- -NMAR:::.kernel(xi, a$d, rbind(a$d$X, a$d$X0), rbind(a$d$V, a$d$V0))$lodds
  R <- rep(1:0, c(sum(r), sum(!r)))
  l0 <- n * (mean(r) * log(mean(r)) + mean(!r) * log(mean(!r)))
  expect_lt(sum(plogis((2 * R - 1) * l, log.p = TRUE)), l0 - 50)
  p <- glm(R ~ 1, binomial, offset = l)
  expect_equal(NMAR:::.tilt_loglik(xi, a$d), as.numeric(logLik(p)), tolerance = 1e-8)
  expect_gt(NMAR:::.tilt_loglik(xi, a$d), l0 + 50)
})

test_that("morikawa is the default for a normal outcome with a logit link only", {
  skip_on_cran() # slow
  f <- function(d, ...) NMAR:::nmar_fit(r ~ y + v, d, outcome = y ~ v + z,
                                        method = "exptilt", ...)
  d <- tilt_data("gaussian")
  a <- f(d)
  expect_identical(a$options$score, "morikawa")
  expect_equal(coef(a), coef(f(d, score = "morikawa")))
  expect_identical(f(d, link = "probit")$options$score, "riddles")
  expect_identical(f(tilt_data("binomial"), family = binomial())$options$score, "riddles")
  expect_error(f(d, link = "probit", score = "morikawa"), "logit link")
})

test_that("a solved outcome model with many equal rows counts as solved", {
  # rounding errors of the deviance are larger than the limit of glm.fit()
  p <- data.frame(voting[rep(1:8, 2), c("Gender", "Age_group")], A = rep(1:0, each = 8),
                  n = c(voting$Voted_A, voting$Voted_B + voting$Other))
  v <- p[rep(1:16, p$n), ]
  X <- model.matrix(~ Age_group + Gender, v)
  f <- .resp_family(binomial(), 30L)$fit(X, v$A)
  expect_true(f$conv)
  expect_equal(f$phi, unname(coef(glm(A ~ Age_group + Gender, binomial, v))), tolerance = 1e-8)
})

test_that("an extreme covariate value is not separation", {
  set.seed(5)
  x <- c(rnorm(300), -40)                        # fitted probability of the last unit: about 1e-30
  y <- c(rbinom(300, 1, plogis(-0.5 + 1.7 * x[1:300])), 0)
  X <- cbind(1, x)
  for (link in c("logit", "probit")) {
    f <- .resp_family(binomial(link), 30L)$fit(X, y)
    expect_true(f$conv)
    expect_equal(f$phi, unname(suppressWarnings(coef(glm(y ~ x, binomial(link),
                                                                 epsilon = 1e-12)))), tolerance = 1e-6)
    # separation: complete, by one category, and with weights
    s <- function(X, y, m = NULL) .resp_family(binomial(link), 30L)$fit(X, y, m)[c("conv", "separation")]
    no <- list(conv = FALSE, separation = TRUE)
    expect_identical(s(X, as.numeric(x > 0)), no)
    g <- rep(0:1, c(280, 21))
    y2 <- ifelse(g == 1, 1, y)
    expect_identical(s(cbind(X, g), y2), no)
    expect_identical(s(cbind(X, g), y2, runif(301, 1, 50)), no)
  }
})
