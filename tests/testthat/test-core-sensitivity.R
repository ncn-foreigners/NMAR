quiet <- function(x) suppressWarnings(suppressMessages(x))

test_that("fixed direct effects enter every equation", {
  s <- sim_ps(900)
  f0 <- ps_nmar(f_out, f_resp, s$data, s$totals, imputation = "mean")
  f1 <- ps_nmar(f_out, f_resp, s$data, s$totals, imputation = "mean", delta = c(age = 0))
  expect_equal(f1$xi, f0$xi)
  expect_equal(f1$se, f0$se)
  nj <- ns(".num_jac")
  dl <- c(age = 0.01, earners = -0.2)
  for (m in c("calibration", "chang_kott")) for (l in c("logit", "probit")) {
    f <- ps_nmar(f_out, f_resp, s$data, s$totals, imputation = "mean", link = l,
                 method = m, delta = dl)
    d <- f$d
    x <- unname(f$xi) + 0.01
    M <- if (m == "chang_kott") ns(".ck_M")(x, d)
    A <- ns(".A_stack")(x, d, M)
    An <- nj(function(q) ns(".U_stack")(q, d, M), x, typ = d$typ)
    expect_lt(max(abs(A - An) / apply(abs(An), 1, max)), 1e-6)
    eta <- drop(d$V %*% f$xi[8:11]) + f$xi[[12]] * d$y +
      0.01 * d$X[, "age"] - 0.2 * d$X[, "earners"]
    expect_equal(unname(f$p_obs), unname(d$link$p(eta)))
  }
  r <- sim_resp("binomial", 1500)
  g <- ps_nmar(y ~ v + z, ~ v, r$data, r$totals[1], model = "respondents",
               method = "mip", family = binomial, delta = c(z = 0.2), imputation = "mean")
  x <- unname(g$xi) + 0.01
  An <- nj(function(q) ns(".U_stack")(q, g$d), x, typ = g$d$typ)
  expect_lt(max(abs(ns(".A_stack")(x, g$d) - An) / apply(abs(An), 1, max)), 1e-6)
  b <- nmar_boot(f1, B = 4, type = "unconditional", seed = 1)
  expect_equal(b$n_ok, 4L)
  expect_output(print(summary(f)), "Fixed direct effects")
})

test_that("a known direct effect is corrected", {
  set.seed(11)
  s <- sim_ps(12000)
  dat <- s$data
  lin <- with(dat, -0.2 * gender + 0.1 * hhsize + 0.8 * distB + 0.03 * (age - 44) -
                0.8 * s$ly)
  g0 <- uniroot(function(a) mean(plogis(a + lin)) - 0.4, c(-50, 50))$root
  dat$ly <- ifelse(runif(nrow(dat)) < plogis(g0 + lin), s$ly, NA)
  f <- ps_nmar(f_out, f_resp, dat, s$totals, imputation = "mean")
  h <- ps_nmar(f_out, f_resp, dat, s$totals, imputation = "mean", delta = c(age = 0.03))
  tz <- function(o) unname((o$estimates[1:3] - mean(s$ly)) / o$se[1:3])
  expect_true(all(abs(tz(f)) > 4))
  expect_true(all(abs(tz(h)) < 3))
  expect_lt(abs(h$xi[["resp:ly"]] + 0.8) / sqrt(h$vcov["resp:ly", "resp:ly"]), 3)
})

test_that("Gaussian f_R with logit link: the path is observationally equivalent", {
  r <- sim_resp("gaussian", 1000)
  f <- ps_nmar(y ~ v + z, ~ v, r$data, r$totals[1], model = "respondents",
               method = "mip", imputation = "mean")
  d <- f$d
  x <- unname(f$xi)                       # (b0, bv, bz, log sigma, g0, gv, gy)
  s2 <- exp(2 * x[4])
  p0 <- ns(".pi_marg")(x, d)
  m0 <- ns(".mom_Rc")(x, d, d$X, d$V)$m0
  for (k in c(-0.7, 0.4, x[7])) {
    y <- x
    y[5] <- x[5] + k * x[1] + k * (k - 2 * x[7]) * s2 / 2
    y[6] <- x[6] + k * x[2]
    y[7] <- x[7] - k
    e <- d
    e$dX <- c(0, 0, k * x[3])
    expect_equal(ns(".pi_marg")(y, e), p0, tolerance = 1e-12)
    expect_equal(ns(".mom_Rc")(y, e, d$X, d$V)$m0, m0 + k * s2, tolerance = 1e-12)
  }
  s <- nmar_sensitivity(f, kappa = seq(-0.6, 0.6, 0.2))
  sl <- diff(s$path$Y2) / diff(s$path$kappa)
  expect_equal(sl, rep(s2 * (1 - f$r / f$n), length(sl)), tolerance = 0.05)
})

test_that("nmar_sensitivity follows the path and reports it consistently", {
  skip_on_cran() # slow
  s <- sim_ps(1700, seed = 3)
  f <- ps_nmar(f_out, f_resp, s$data, s$totals, target = exp, imputation = "mean")
  z <- nmar_sensitivity(f, reference = 3900)
  p <- z$path
  expect_equal(p$phi, c(0, 0.25, 0.5, 0.75, 1), tolerance = 1e-6)
  i0 <- which(p$kappa == 0)
  expect_equal(unlist(p[i0, c("Y1", "Y2", "Y3")]), f$estimates[1:3])
  expect_equal(p$se_Y1[i0], f$se[["Y1_sandwich"]])
  # blind direction: gamma_y falls one for one, J hardly moves
  expect_equal(diff(p$gamma_y) / diff(p$kappa), rep(-1, 4), tolerance = 0.02)
  expect_lt(diff(range(p$J)), 0.1)
  expect_lt(abs(z$mar[["gamma_y"]]), 1e-6)
  # same as a direct fit
  one <- ps_nmar(f_out, f_resp, s$data, s$totals, target = exp, imputation = "mean",
                 delta = p$kappa[2] * z$direction)
  expect_equal(unlist(p[2, c("Y1", "Y2", "Y3")]), one$estimates[1:3], tolerance = 1e-7)
  # reference value and local derivatives
  k <- z$reference["Y1", "estimate"]
  at <- ps_nmar(f_out, f_resp, s$data, s$totals, target = exp, imputation = "mean",
                delta = k * z$direction)
  expect_equal(at$estimates[["Y1"]], 3900, tolerance = 1e-4)
  h <- -1e-3
  num <- (approx(p$kappa, p$Y1, h)$y - f$estimates[["Y1"]]) / h
  expect_equal(sum(z$local[, "Y1"] * z$direction), num, tolerance = 0.03)
  # other directions are visible to the J test
  a <- nmar_sensitivity(f, covariates = "age", kappa = c(-1.2, 1.2))
  expect_gt(max(a$path$J), 5)
  u <- nmar_sensitivity(f, direction = c(age = 0.01), kappa = 1)
  expect_equal(u$path$strength[2], z$local[["age", "partial_sd"]] * 0.01)
  expect_output(print(z), "proxy pattern-mixture")
  w <- nmar_sensitivity(f, kappa = c(-0.3, 0.3))
  expect_true(is.na(w$path$phi[3]))                 # opposite sign of gamma_y
  expect_equal(w$ppma[c("phi", "Y1")], p[c(1, 3, 5), c("phi", "Y1")],
               tolerance = 1e-6, ignore_attr = TRUE)
  expect_output(print(w), "phi=0.5")
  expect_output(print(a), "Response at random")
  expect_true(all(is.na(a$path$phi[a$path$kappa != 0])))
  expect_error(nmar_sensitivity(f, phi = 0.5, kappa = 1), "not both")
  expect_error(nmar_sensitivity(f, phi = 1.2), "0, 1")
  expect_error(nmar_sensitivity(f, phi = 0.5, covariates = "age"), "default direction")
  expect_output(print(a), "Union of the 95% intervals")
  pdf(NULL)
  on.exit(dev.off())
  expect_s3_class(plot(z), "nmar_sensitivity")
  expect_error(plot(nmar_sensitivity(f), "Y4"))
})

test_that("the missing-at-random point is found when gamma_y is close to zero", {
  s <- sim_ps(1700, seed = 3)
  fit <- function(m) {                       # shift one total until gamma_y = 0
    s$totals["age"] <- m * nrow(s$data)
    ps_nmar(f_out, f_resp, s$data, s$totals, imputation = "mean")
  }
  m0 <- s$totals[["age"]] / nrow(s$data)
  g <- function(m) fit(m)$xi[["resp:ly"]]
  m <- uniroot(g, m0 + c(-1.5, 1.5), tol = 1e-7)$root
  f <- fit(m)
  expect_lt(abs(f$xi[["resp:ly"]]), 1e-4)
  z <- nmar_sensitivity(f, covariates = "age", kappa = 0.1)
  expect_false(is.null(z$mar))
  expect_lt(abs(z$mar[["gamma_y"]]), 1e-6)
  expect_lt(abs(z$mar[["kappa"]]), 1e-3)
})

test_that("nmar_sensitivity works for the other routes and checks its input", {
  skip_on_cran() # slow
  s <- sim_ps(1200)
  dat <- s$data
  dat[is.na(dat$ly), c("gender", "age", "earners", "hhsize", "distB")] <- NA
  f <- ps_nmar(f_out, f_resp, dat, s$totals, imputation = "mean")
  z <- nmar_sensitivity(f, kappa = 0.2)
  expect_true(all(is.na(z$path$Y2)))
  expect_output(print(z), "Y3")
  expect_error(plot(z, "Y2"), "not available")
  for (fm in c("binomial", "poisson")) {
    r <- sim_resp(fm, 1500)
    g <- ps_nmar(y ~ v + z, ~ v, r$data, r$totals, model = "respondents", family = fm,
                 imputation = "mean")
    p <- nmar_sensitivity(g, kappa = c(-0.2, 0.2))$path
    expect_true(all(p$converged))
    expect_true(all(is.na(p$J)))
    expect_equal(diff(p$gamma_y), c(-0.2, -0.2), tolerance = 0.1)
  }
  expect_error(nmar_sensitivity(f, covariates = "gender"), "Not among")
  expect_error(nmar_sensitivity(f, direction = c(age = 1)), "kappa")
  expect_error(nmar_sensitivity(f, direction = c(hhsize = 1), kappa = 1), "outside")
  expect_error(nmar_sensitivity(f, reference = NA), "single number")
  expect_error(ps_nmar(f_out, f_resp, s$data, s$totals, delta = 0.1), "named")
  h <- ps_nmar(f_out, f_resp, s$data, s$totals, delta = c(age = 0.01))
  expect_error(nmar_sensitivity(h), "without")
  m <- quiet(ps_nmar(f_out, f_resp, sim_ps(500)$data, sim_ps(500)$totals, method = "mle",
                     imputation = "mean", control = ps_control(multistart = FALSE)))
  if (m$converged) expect_error(nmar_sensitivity(m), "mle")
})

test_that("summary names the sampling approximation in use", {
  s <- sim_ps(600)
  f <- ps_nmar(f_out, f_resp, s$data, s$totals, sampling = "fixed")
  expect_output(print(summary(f)), "fixed-size sampling design")
  g <- ps_nmar(f_out, f_resp, s$data, s$totals, sampling = "poisson")
  expect_output(print(summary(g)), "Poisson sampling design")
})

test_that("phi is the parameter of proxy pattern-mixture analysis", {
  skip_on_cran() # slow
  set.seed(1)
  n <- 30000
  v <- rbinom(n, 1, 0.4)
  z1 <- rnorm(n)
  z2 <- rnorm(n)
  mu <- 2 + 0.3 * v + 0.7 * z1 - 0.4 * z2
  R <- runif(n) < plogis(1.6 + 0.5 * v - 0.8 * mu - 0.32 * 0.36)
  d <- data.frame(v, z1, z2, y = ifelse(R, rnorm(n, mu, 0.6), NA))
  f <- ps_nmar(y ~ v + z1 + z2, ~ v, d, c("(Intercept)" = n), model = "respondents",
               method = "mip", imputation = "mean")
  s <- nmar_sensitivity(f)
  X <- drop(cbind(z1, z2) %*% s$direction)
  # maximum likelihood estimator of Andridge and Little (2011), within v
  ppma <- vapply(s$path$phi, function(p) {
    g <- (p + (1 - p) * s$rho) / (p * s$rho + 1 - p)
    sum(vapply(0:1, function(k) {
      r <- R & v == k
      m <- !R & v == k
      sum(d$y[r]) + sum(m) * (mean(d$y[r]) + g / s$rho * (mean(X[m]) - mean(X[r])))
    }, 0)) / n
  }, 0)
  expect_equal(s$path$Y2, ppma, tolerance = 2e-3)
  expect_equal(s$ppma$phi, c(0, 0.5, 1))
})
