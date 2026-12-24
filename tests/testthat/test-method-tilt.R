nf <- function(...) NMAR:::nmar_fit(...)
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

test_that("the default score equals the core of psnmar for four families", {
  for (f in c("gaussian", "binomial", "poisson", "Gamma")) {
    d <- tilt_data(f)
    fam <- if (f == "Gamma") Gamma("log") else get(f)()
    a <- nf(r ~ y + v, d, outcome = y ~ v + z, method = "tilt", family = fam)
    p <- psr(y ~ v + z, ~v, d, family = fam)
    expect_true(a$converged)
    expect_identical(names(coef(a)), c("(Intercept)", "y", "v"))
    expect_same_fit(a, p)
  }
})

test_that("weights, both variances, informative sampling and other links", {
  d <- tilt_data("gaussian")
  o <- y ~ v + z
  p <- psr(o, ~v, d, weights = "w")
  expect_same_fit(nf(r ~ y + v, d, outcome = o, method = "tilt", weights = "w"), p)
  p <- psr(o, ~v, d, weights = "w", sampling = "wr")
  expect_same_fit(nf(r ~ y + v, d, outcome = o, method = "tilt", weights = "w",
                     variance = "superpopulation"), p)
  p <- psr(o, ~v, d, weights = "w", informative = TRUE)
  expect_same_fit(nf(r ~ y + v, d, outcome = o, method = "tilt", weights = "w",
                     informative = TRUE), p)
  p <- psr(o, ~v, d, sampling = "fixed")
  expect_same_fit(nf(r ~ y + v, d, outcome = o, method = "tilt",
                     variance = "finite"), p)
  p <- psr(o, ~v, d, weights = "w", pop_totals = c("(Intercept)" = 6100))
  expect_same_fit(nf(r ~ y + v, d, outcome = o, method = "tilt", weights = "w",
                     totals = c("(Intercept)" = 6100)), p)
  for (l in c("probit", "cloglog")) {
    p <- psr(o, ~v, d, link = l)
    expect_same_fit(nf(r ~ y + v, d, outcome = o, method = "tilt", link = l), p)
  }
})

test_that("survey designs, with and without a finite population correction", {
  skip_if_not_installed("survey")
  d <- tilt_data("gaussian")
  d$fpc <- 600
  for (fpc in list(NULL, ~fpc)) {
    des <- survey::svydesign(ids = ~1, strata = ~h, weights = ~w, data = d, fpc = fpc)
    a <- nf(r ~ y + v, des, outcome = y ~ v + z, method = "tilt")
    expect_same_fit(a, psr(y ~ v + z, ~v, des))
  }
})

test_that("a transformed outcome is modelled and averaged on its own scale", {
  d <- tilt_data("gaussian")
  d$inc <- exp(d$y)
  a <- nf(r ~ v + log(inc), d, outcome = log(inc) ~ v + z, method = "tilt")
  b <- nf(r ~ v + y, d, outcome = y ~ v + z, method = "tilt")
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
  expect_error(nf(r ~ y + v, e, outcome = y ~ v + z, method = "tilt"),
               "covariates of all nonrespondents.*z")
  e <- replace(d, "v", list(replace(d$v, i, NA)))
  expect_error(nf(r ~ y + v, e, outcome = y ~ z, method = "tilt"),
               "covariates of all nonrespondents.*v")
  e <- replace(d, "w", list(replace(d$w, i, NA)))
  expect_error(nf(r ~ y + v, e, outcome = y ~ v + z, method = "tilt", weights = "w",
                  totals = c("(Intercept)" = 6100)), "weights of all nonrespondents")
  expect_error(nf(r ~ y + v, d[d$r == 1, ], outcome = y ~ v + z, method = "tilt",
                  totals = c("(Intercept)" = 6100)), "no nonrespondents")
})

test_that("models without an instrument are errors, instruments are reported", {
  d <- tilt_data("gaussian")
  expect_error(nf(r ~ y + v, d, outcome = y ~ v, method = "tilt"),
               "no covariate outside the response model")
  expect_error(nf(r ~ y + v, d, outcome = y ~ I(1 - v), method = "tilt"),
               "no covariate outside the response model")
  expect_error(nf(r ~ y + v, d, method = "tilt"), "needs `outcome`")
  a <- nf(r ~ y + v, d, outcome = y ~ v + z + I(z^2), method = "tilt")
  expect_identical(a$instruments, c("z", "I(z^2)"))
})

test_that("other input errors are clear", {
  d <- tilt_data("gaussian")
  expect_error(nf(r ~ y + v, d, calib = ~ v + z, outcome = y ~ v + z,
                  method = "tilt"), "`calib` is not used")
  expect_error(nf(r ~ y + v, d, outcome = y ~ v + z, method = "tilt",
                  family = binomial()), "0/1")
  d$b <- factor(d$y > 2)
  expect_error(nf(r ~ b + v, d, outcome = b ~ v + z, method = "tilt"), "numeric")
  d$g <- factor(ifelse(d$r == 0 & d$z > 1, "c", ifelse(d$v == 1, "a", "b")))
  expect_error(nf(r ~ y + g, d, outcome = y ~ z, method = "tilt"),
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
  # Here ps_nmar() stops at gamma_y = -11 with Y2 = 5.04 as if it had converged;
  # the mean is 1.01.
  d <- skew_data(500, 79, "left")
  expect_warning(a <- nf(r ~ x1 + y, d, outcome = y ~ x1 + x2, method = "tilt"),
                 "not solved")
  expect_false(a$converged)
  expect_true(all(is.na(coef(a))) && all(is.na(a$vcov)))
  expect_true(all(is.na(unlist(fm(a, ~ y + x1)))))
})

test_that("a solution that explains response badly is not used", {
  d <- tilt_data("gaussian")
  a <- nf(r ~ y + v, d, outcome = y ~ v + z, method = "tilt", link = "cloglog")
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
  expect_warning(b <- NMAR:::.tilt_choose(out, s, xi, o$pos), "worse than a constant")
  expect_false(b$converged)
  # two solutions that agree with the response indicators: a warning
  s2 <- rbind(s, s)
  s2[, 4] <- a$roots[1, "loglik"] - c(0, 1)
  expect_warning(b <- NMAR:::.tilt_choose(out, s2, xi, o$pos), "have 2 solutions")
  expect_true(b$converged)
})

test_that("a separated outcome model gives NA and a warning", {
  d <- tilt_data("binomial")
  d$q <- ifelse(d$r == 1 & d$y == 1, 1, -1) + rnorm(nrow(d), 0, 0.01)
  expect_warning(expect_warning(
    a <- nf(r ~ y + v, d, outcome = y ~ v + q, method = "tilt", family = binomial()),
    "Separation"), "not solved")
  expect_true(all(is.na(coef(a))))
})
