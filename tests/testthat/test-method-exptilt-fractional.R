# expectation = "fractional" of method_exptilt(), its grid, the families by name, bootstrap
frac_data <- function(n, kind = "normal", seed = 1, sigma = 1, gy = 0.5) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  m <- 0.5 * x1 + 0.7 * x2
  y <- switch(kind, normal = m + sigma * rnorm(n), lognormal = exp(m + sigma * rnorm(n)),
              exponential = rexp(n) * exp(m), binomial = as.numeric(m + rnorm(n) > 0))
  r <- runif(n) < plogis(1 + 0.3 * x1 - gy * y)
  data.frame(y = ifelse(r, y, NA), x1, x2, w = sample(1:3, n, TRUE))
}
frac_fit <- function(d, family = "normal", ..., f = y ~ x2 | x1, reps = 0) {
  suppressWarnings(nmar(f, d, method = method_exptilt("riddles", family = family,
    expectation = "fractional", bootstrap_reps = reps, ...)))
}

test_that("the estimates solve the equations of the paper", {
  # score of Riddles, Kim and Im (2016, eq. 13 and 15), written with loops over units
  dens <- list(normal = function(y, e, s) dnorm(y, e, s), lognormal = function(y, e, s) dlnorm(y, e, s),
               exponential = function(y, e, s) dexp(y, exp(-e)),
               binomial = function(y, e, s) dbinom(y, 1, plogis(e)))
  F <- list(logit = plogis, probit = pnorm)
  dF <- list(logit = dlogis, probit = dnorm)
  for (k in names(dens)) for (link in names(F)) {
    d <- frac_data(200, k, seed = 4, gy = if (k == "normal") 0.5 else 0.2)
    fit <- frac_fit(d, if (k == "binomial") binomial() else k, link = link)
    r <- !is.na(d$y)
    y <- d$y[r]
    b <- switch(k, normal = coef(lm(y ~ x1 + x2, d)), lognormal = coef(lm(log(y) ~ x1 + x2, d)),
                exponential = coef(glm(y ~ x1 + x2, Gamma("log"), d, epsilon = 1e-14)),
                binomial = coef(glm(y ~ x1 + x2, binomial, d, epsilon = 1e-14)))
    e <- drop(cbind(1, d$x1, d$x2) %*% b)
    s <- sqrt(mean(((if (k == "lognormal") log(y) else y) - e[r])^2))
    g <- coef(fit)[c("(Intercept)", "x1", "y")]
    C <- vapply(y, function(t) sum(dens[[k]](t, e[r], s)), 0)
    S <- numeric(3)
    for (i in which(r)) {
      u <- c(1, d$x1[i], d$y[i])
      S <- S + dF[[link]](sum(u * g)) / F[[link]](sum(u * g)) * u
    }
    for (i in which(!r)) {
      h <- g[[1]] + g[[2]] * d$x1[i] + g[[3]] * y
      p <- F[[link]](h)
      W <- dens[[k]](y, e[i], s) / C * (1 - p) / p
      S <- S - colSums(W * dF[[link]](h) / (1 - p) * cbind(1, d$x1[i], y)) / sum(W)
    }
    expect_lt(max(abs(S)), 1e-5)
    p <- F[[link]](g[[1]] + g[[2]] * d$x1[r] + g[[3]] * y)
    expect_equal(fit$y_hat, sum(y / p) / sum(1 / p), tolerance = 1e-10)
    expect_equal(sum(weights(fit) * y), fit$y_hat, tolerance = 1e-10)
    expect_true(is.na(fit$se))
  }
})

test_that("Jacobian of the fractional equations", {
  d <- frac_data(150, seed = 8)
  for (link in c("logit", "probit", "cloglog")) for (steps in c(3, Inf)) {
    f <- frac_fit(d, link = link)$extra$fit
    o <- .frac_set(f$d, unname(f$xi), steps)
    xi <- .with_gamma(unname(f$xi), o, c(0.8, 0.2, -0.3))
    fn <- function(g) {
      q <- .q_mip(.with_gamma(xi, o, g), o)
      colSums(q$R) + colSums(q$Rc)
    }
    expect_equal(.jac_mip(xi, o, TRUE), unname(.num_jac(fn, c(0.8, 0.2, -0.3))), tolerance = 1e-5,
                 info = link)
    # without the kernel in memory, and the general formula instead of that for the logit link
    o2 <- o
    o2$frac$K <- NULL
    expect_equal(.q_mip(xi, o2), .q_mip(xi, o))
    if (link == "logit") {
      o2$link$name <- "other"
      expect_equal(.q_mip(xi, o2), .q_mip(xi, o))
      expect_equal(.jac_mip(xi, o2, TRUE), .jac_mip(xi, o, TRUE))
    }
  }
})

test_that("grid weights keep moments up to order 3 and integrate smooth functions", {
  set.seed(1)
  y <- c(rexp(500), 25)
  w <- runif(501, 1, 3)
  s <- sd(y)
  t <- .frac_grid(y, function(y) y / s + log(y))
  expect_lt(length(t), 501)
  expect_identical(range(t), range(y))
  m <- drop(.frac_masses(y, w, t))
  for (k in 0:3) expect_equal(sum(m * t^k), sum(w * y^k), tolerance = 1e-10, info = k)
  expect_equal(sum(m * exp(-t)), sum(w * exp(-y)), tolerance = 1e-6)
  # few distinct outcomes: no grid
  expect_null(.frac_grid(c(0, 1, 1, 0), function(y) 100 * y))
  expect_identical(.frac_support(c(2, 5, 2), c(1, 2, 3), function(y) y),
                   list(t = c(2, 5), m = c(4, 2), m2 = c(10, 4), grid = FALSE))
})

test_that("the grid gives the estimates with all outcomes", {
  skip_on_cran() # slow
  for (k in c("normal", "lognormal", "exponential")) for (link in if (k == "normal") c("logit", "probit") else "logit") {
    d <- frac_data(2600, k, seed = 2, gy = if (k == "normal") 0.5 else 0.2)
    a <- frac_fit(d, k, link = link, exact = TRUE)
    b <- frac_fit(d, k, link = link)
    expect_null(a$diagnostics$grid_points)
    expect_lt(b$diagnostics$grid_points, 500)
    expect_equal(b$y_hat, a$y_hat, tolerance = 1e-5, info = paste(k, link))
    expect_equal(coef(b), coef(a), tolerance = 1e-4, info = paste(k, link))
  }
  expect_output(print(b), "fractional weights \\([0-9]+ grid points\\)")
  # no matrix with a row for each nonrespondent in the result
  expect_null(b$extra$fit$d$frac$K)
})

test_that("the grid for other families", {
  skip_on_cran() # slow
  d <- frac_data(2600, "lognormal", seed = 5, gy = 0.2)
  a <- frac_fit(d, Gamma("log"), exact = TRUE)
  b <- frac_fit(d, Gamma("log"))
  expect_equal(b$y_hat, a$y_hat, tolerance = 1e-4)
  skip_if_not_installed("distributions3")
  ln <- nmar_family(function(mu, s) distributions3::LogNormal(log_mu = mu, log_sigma = s))
  b <- frac_fit(d, ln)
  expect_lt(b$diagnostics$grid_points, 700)
  expect_equal(b$y_hat, frac_fit(d, "lognormal")$y_hat, tolerance = 1e-5)
})

test_that("a nonrespondent far from the outcomes of respondents", {
  skip_on_cran() # slow
  # outside their range: the largest outcome is a point of the grid
  d <- frac_data(2600)
  d[1, c("y", "x1", "x2")] <- list(NA, 0, 45)
  b <- frac_fit(d)
  expect_lt(b$diagnostics$grid_points, 200)
  expect_equal(b$y_hat, frac_fit(d, exact = TRUE)$y_hat, tolerance = 1e-4)
  # in a gap of 66 residual standard deviations: the grid is too coarse, all outcomes are used
  d[1:3, c("y", "x1", "x2")] <- list(c(NA, 70.03, 75), 0, c(55, 100, 107))
  b <- frac_fit(d)
  expect_null(b$diagnostics$grid_points)
  expect_equal(b$y_hat, frac_fit(d, exact = TRUE)$y_hat, tolerance = 1e-8)
})

test_that("a binary outcome: sums over two points equal the integral", {
  d <- frac_data(1500, "binomial")
  a <- frac_fit(d, binomial())
  b <- nmar(y ~ x2 | x1, d, method = method_exptilt(family = binomial()))
  expect_equal(coef(a), coef(b), tolerance = 1e-7)
})

test_that("integer weights equal repeated rows", {
  skip_if_not_installed("survey")
  for (k in c("normal", "lognormal", "exponential")) {
    d <- frac_data(300, k, seed = 6, gy = 0.2)
    long <- d[rep(seq_len(300), d$w), ]
    a <- suppressWarnings(nmar(y ~ x2 | x1, d, weights = w, method = method_exptilt("riddles",
      family = k, expectation = "fractional", bootstrap_reps = 0)))
    b <- frac_fit(long, k)
    expect_equal(a$y_hat, b$y_hat, tolerance = 1e-7, info = k)
    expect_equal(coef(a), coef(b), tolerance = 1e-6, info = k)
  }
})

test_that("a log-normal outcome with response falling in the outcome", {
  # the integral does not exist, the sums over respondents do
  d <- frac_data(1500, "lognormal", seed = 3, gy = 0.2)
  a <- suppressWarnings(nmar(y ~ x2 | x1, d, method = method_exptilt(family = "lognormal", expectation = "quadrature")))
  expect_true(is.na(a$y_hat))
  e <- method_exptilt(family = "lognormal")
  expect_identical(e$options[c("expectation", "bootstrap_reps")], list(expectation = "fractional", bootstrap_reps = 50L))
  set.seed(3)
  x1 <- rnorm(1500)
  m <- 0.5 * x1 + 0.7 * rnorm(1500)
  true <- mean(exp(m + rnorm(1500)))
  naive <- mean(d$y, na.rm = TRUE)
  b <- frac_fit(d, "lognormal")$y_hat
  expect_lt(abs(b - true), abs(naive - true) / 2)
})

test_that("families by name equal those of distributions3", {
  skip_on_cran() # slow
  skip_if_not_installed("distributions3")
  ln <- nmar_family(function(mu, s) distributions3::LogNormal(log_mu = mu, log_sigma = s))
  ex <- nmar_family(function(mu) distributions3::Exponential(rate = 1 / mu), link = "log")
  set.seed(3)
  n <- 500
  d <- data.frame(x1 = runif(n, -1, 1), x2 = runif(n, -1, 1))
  m <- exp(0.3 * d$x1 + 0.8 * d$x2)
  for (k in c("lognormal", "exponential")) {
    if (k == "lognormal") {
      y <- m * exp(0.5 * rnorm(n))
      d$y <- ifelse(runif(n) < plogis(0.3 + 0.5 * y), y, NA)
    } else {                                     # respondents have mean m, nonrespondents rate 1 / m + 0.3
      r <- runif(n) < 1 / (1 + exp(-0.2) / (1 + 0.3 * m))
      d$y <- ifelse(r, rexp(n) * m, NA)
    }
    for (e in list(function(f) method_exptilt("riddles", family = f, expectation = "quadrature"),
                   function(f) method_selection(family = f))) {
      a <- suppressWarnings(nmar(y ~ x2 | x1, d, method = e(k)))
      b <- suppressWarnings(nmar(y ~ x2 | x1, d, method = e(if (k == "lognormal") ln else ex)))
      expect_true(is.finite(a$se))
      expect_equal(c(a$y_hat, a$se), c(b$y_hat, b$se), tolerance = 1e-5, info = k)
      expect_equal(coef(a), coef(b), tolerance = 1e-5, info = k)
    }
    # draws of nonrespondents have the expected value of the model
    a <- suppressWarnings(nmar(y ~ x2 | x1, d, method = method_exptilt("riddles", family = k, expectation = "quadrature")))
    i <- nmar_impute(a, M = 200, seed = 1)
    v <- predict(a, type = "nonrespondents")[is.na(d$y)]
    expect_equal(mean(i$y), mean(v), tolerance = 0.02, info = k)
  }
  d$y[which(!is.na(d$y))[1]] <- 0
  for (k in c("lognormal", "exponential")) {
    expect_error(nmar(y ~ x2 | x1, d, method = method_exptilt(family = k)), "positive outcomes")
  }
  expect_error(nmar(y ~ x2 | x1, d, method = method_exptilt(family = quasi())), "Supported families")
})

test_that("bootstrap standard errors", {
  d <- frac_data(300, seed = 9)
  set.seed(5)
  a <- frac_fit(d, reps = 8)
  set.seed(5)
  v <- vapply(1:8, function(b) frac_fit(d[sample.int(300, 300, TRUE), ])$y_hat, 0)
  expect_equal(a$se, sd(v), tolerance = 1e-5)
  expect_identical(a$inference$variance_method, "bootstrap")
  expect_equal(diff(as.numeric(confint(a))), 2 * qnorm(0.975) * a$se)
  # also with analytic standard errors available
  e <- function(B) nmar(y ~ x2 | x1, d, method = method_exptilt(bootstrap_reps = B))
  set.seed(5)
  b <- e(60)
  expect_identical(b$y_hat, e(0)$y_hat)
  expect_equal(b$se, e(NULL)$se, tolerance = 0.3)
  expect_false(b$se == e(0)$se)
})

test_that("bootstrap standard errors with weights", {
  skip_if_not_installed("svrep")
  d <- frac_data(400, seed = 9)
  des <- survey::svydesign(ids = ~1, weights = ~w, data = d)
  go <- function(e) {
    set.seed(1)
    suppressMessages(suppressWarnings(nmar(y ~ x2 | x1, des, method = e)))
  }
  f <- go(method_exptilt(expectation = "fractional", bootstrap_reps = 60))
  q <- go(method_exptilt("riddles", informative = TRUE))
  b <- go(method_exptilt("riddles", informative = TRUE, bootstrap_reps = 60))
  expect_equal(f$se, q$se, tolerance = 0.35)
  expect_equal(b$se, q$se, tolerance = 0.35)
  expect_error(go(method_exptilt(bootstrap_reps = 10)), "informative = TRUE")
})

test_that("options of the expectations", {
  expect_error(method_exptilt("morikawa", expectation = "fractional"), "riddles")
  expect_error(method_exptilt(exact = TRUE), "fractional")
  expect_error(method_exptilt(expectation = "fractional", exact = NA), "TRUE or FALSE")
  expect_error(method_exptilt(bootstrap_reps = 1), "at least 2")
  expect_identical(method_exptilt()$options$bootstrap_reps, 0L)
  expect_identical(method_exptilt()$options$expectation, "quadrature")
  d <- frac_data(300)
  f <- frac_fit(d)
  expect_identical(f$inference$variance_method, "none")
  expect_error(nmar_impute(f), "quadrature")
  expect_error(nmar_diagnostics(f), "quadrature")
  expect_equal(coef(frac_fit(d, gaussian())), coef(f))
})

test_that("a bad solution gives a warning", {
  set.seed(2)
  d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
  y <- d$x1 + d$x2 + 0.001 * rnorm(300)
  d$y <- ifelse(runif(300) < plogis(1 - 0.5 * y), y, NA)
  expect_warning(nmar(y ~ x2 | x1, d, method = method_exptilt(expectation = "fractional", bootstrap_reps = 0)),
                 "fewer than 3 respondents")
})
