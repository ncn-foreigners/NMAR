# nmar_index(): SMUB, SMAB and MUBP
index_data <- function(n, seed = 1, k = 0.5) {
  set.seed(seed)
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), g = factor(sample(letters[1:3], n, TRUE)), w = runif(n, 1, 3))
  y <- 1 + d$x1 + 0.5 * d$x2 + 0.3 * (d$g == "b") + rnorm(n)
  d$y <- ifelse(runif(n) < plogis(1.5 - k * y), y, NA)
  d$high <- as.numeric(d$y > 1)
  d
}

test_that("a normal outcome: the formulas of the paper", {
  d <- index_data(400)
  phi <- c(0, 0.3, 0.5, 1)
  a <- nmar_index(y ~ x1 + x2 + g, d, phi)
  r <- !is.na(d$y)
  X <- predict(lm(y ~ x1 + x2 + g, d), d)
  s <- function(v) sqrt(mean((v - mean(v))^2))
  cr <- cor(X[r], d$y[r])
  # Little et al. (2020, eq. 10, 12 and 15)
  g <- (phi + (1 - phi) * cr) / (phi * cr + 1 - phi)
  smub <- g * (mean(X[r]) - mean(X)) / s(X[r])
  expect_equal(a$r, cr)
  expect_equal(a$table$smub, smub)
  expect_equal(a$table$smab, smub - cr * (mean(X[r]) - mean(X)) / s(X[r]))
  expect_equal(a$table$mean, mean(d$y[r]) - smub * s(d$y[r]))
  expect_equal(a$table$bias, mean(d$y[r]) - a$table$mean)
  # phi = 0 is the regression estimator
  expect_equal(a$table$mean[1], mean(X))
  expect_equal(a$table$se_smab[1], 0)
  expect_equal(unname(a$range), c(min(a$table$lower), max(a$table$upper)))
  # response depends on the difference of proxy and outcome
  b <- nmar_index(y ~ x1 + x2 + g, d, c(-Inf, -1e9))$table
  expect_equal(b$smub[1], -(mean(X[r]) - mean(X)) / s(X[r]))
  expect_equal(b[1, -1], b[2, -1], tolerance = 1e-6, ignore_attr = TRUE)
})

test_that("a binary outcome: the formulas of the paper", {
  d <- index_data(600)
  phi <- c(0, 0.5, 1)
  a <- nmar_index(high ~ x1 + x2, d, phi)
  expect_identical(a$family, "binomial")
  r <- !is.na(d$high)
  X <- predict(glm(high ~ x1 + x2, binomial("probit"), d, epsilon = 1e-12), d)
  z <- (X - mean(X[r])) / sqrt(mean((X[r] - mean(X[r]))^2))
  u <- qnorm(mean(d$high[r]))
  ll <- function(p) sum(dbinom(d$high[r], 1, pnorm((u + p * z[r]) / sqrt(1 - p^2)), log = TRUE))
  p <- optimize(ll, c(0, 0.99), maximum = TRUE, tol = 1e-10)$maximum
  expect_equal(a$r, p, tolerance = 1e-6)
  # Andridge et al. (2019, eq. 10)
  g <- (phi + (1 - phi) * p) / (phi * p + 1 - phi)
  v <- mean((z[!r] - mean(z[!r]))^2)
  mu0 <- pnorm((u + g * mean(z[!r])) / sqrt(1 + g^2 * (v - 1)))
  expect_equal(a$table$bias, mean(d$high[r]) - mean(r) * mean(d$high[r]) - mean(!r) * mu0, tolerance = 1e-6)
  expect_null(a$table$smub)
  # logical outcome, other family
  d$l <- d$y > 1
  expect_equal(nmar_index(l ~ x1 + x2, d)$table, a$table)
  expect_identical(nmar_index(high ~ x1 + x2, d, family = "gaussian")$family, "gaussian")
})

test_that("phi = 1 is the assumption that all covariates are instruments", {
  skip_on_cran()
  d <- index_data(20000, 3)
  a <- nmar_index(y ~ x1 + x2 + g, d, 1)$table
  b <- nmar(y ~ x1 + x2 + g | 1, d, "exptilt")
  expect_lt(abs(a$mean - b$y_hat), 2 * b$se)
  expect_lt(abs(a$mean - 1.1), 0.05)
})

test_that("standard errors: the derivatives with respect to the weights", {
  skip_if_not_installed("survey")
  d <- index_data(60, 5)
  # variance of w dT / dw, the linearised values, for totals from all sources
  tt <- list(NULL, list(c("(Intercept)" = 200, x1 = 20), "sample"), c("(Intercept)" = 200, x1 = 20, x2 = 10))
  for (y in c("y", "high")) for (t in tt) {
    f <- function(w) {
      d$w <- w
      o <- nmar_index(reformulate(c("x1", "x2"), y), d, c(0, 0.4, 1), weights = w, totals = t)$table
      as.matrix(o[intersect(c("mean", "bias", "smub", "smab"), names(o))])
    }
    se <- nmar_index(reformulate(c("x1", "x2"), y), d, c(0, 0.4, 1), weights = w, totals = t)$table
    L <- sapply(1:60, function(i) {
      h <- replace(numeric(60), i, 1e-3)
      d$w[i] * (f(d$w + h) - f(d$w - h)) / 2e-3
    })
    v <- sqrt(rowSums((L - rowMeans(L))^2) * 60 / 59)
    s <- unlist(se[intersect(c("se", "se_bias", "se_smub", "se_smab"), names(se))])
    expect_equal(unname(s), v, tolerance = if (y == "y") 1e-5 else 1e-3)
  }
  expect_equal(nmar_index(y ~ x1, d)$table$se, nmar_index(y ~ x1, transform(d, w = 2), weights = w)$table$se)
})

test_that("coverage under the model", {
  skip_on_cran() # simulation
  # (x, y) of nonrespondents is moved along V = x* + y, its distribution given V stays
  one <- function(n, latent) {
    x <- rnorm(n)
    u <- 0.3 + 0.8 * x + rnorm(n)
    s <- sqrt(1.64)
    V <- s * x + u
    r <- runif(n) < 0.6
    dV <- 0.5 + 0.2 * (V - 0.3)
    vV <- 2 * 1.64 + 2 * s * 0.8
    x <- x + (!r) * (s + 0.8) / vV * dV
    u <- u + (!r) * (s * 0.8 + 1.64) / vV * dV
    y <- if (latent) as.numeric(u > 0) else u
    list(d = data.frame(x, y = ifelse(r, y, NA)), y = y)
  }
  for (latent in c(FALSE, TRUE)) {
    set.seed(8)
    true <- mean(one(1e6, latent)$y)
    m <- replicate(300, unlist(nmar_index(y ~ x, one(500, latent)$d, 0.5)$table[c("mean", "se")]))
    z <- (m[1, ] - true) / m[2, ]
    expect_lt(abs(mean(z)), 0.2)
    expect_lt(abs(sd(z) - 1), 0.13)
  }
})

test_that("counts, weights, designs and totals", {
  skip_if_not_installed("survey")
  d <- index_data(300, 7)
  d$k <- rep(1:3, 100)
  long <- d[rep(1:300, d$k), ]
  expect_equal(nmar_index(y ~ x1, d, counts = k)$table, nmar_index(y ~ x1, long)$table)
  expect_equal(nmar_index(y ~ x1, d, weights = k)$table$mean, nmar_index(y ~ x1, long)$table$mean)
  a <- nmar_index(high ~ x1 + g, d, weights = w)
  des <- survey::svydesign(~1, weights = ~w, data = d)
  expect_equal(nmar_index(high ~ x1 + g, des)$table, a$table)
  rep <- survey::as.svrepdesign(des, type = "bootstrap", replicates = 200)
  expect_equal(nmar_index(high ~ x1 + g, rep)$table$se, a$table$se, tolerance = 0.25)
  # a finite population correction makes the standard error smaller, but not zero in a census
  fp <- function(N) nmar_index(y ~ x1, survey::svydesign(~1, fpc = rep(N, 300), data = d))$table$se
  expect_true(all(fp(300) < fp(1000) & fp(1000) < fp(1e7)))
  expect_true(all(fp(300) > 0.3 * fp(1e7)))
  # respondents only, with totals of the sample as known totals
  t <- colSums(model.matrix(~ x1 + g, d))
  r <- d[!is.na(d$y), ]
  b <- nmar_index(y ~ x1 + g, r, totals = t)
  expect_equal(b$table$mean, nmar_index(y ~ x1 + g, d)$table$mean)
  expect_true(all(b$table$se < nmar_index(y ~ x1 + g, r, totals = nmar_totals(t, vcov = rep(400, 4)))$table$se))
  h <- nmar_index(high ~ x1 + g, r, totals = t)
  expect_true(h$variance_from_respondents)
  expect_output(print(h), "same variance among nonrespondents")
})

test_that("input errors and output of nmar_index()", {
  d <- index_data(200)
  e <- function(m, ...) expect_error(nmar_index(...), m)
  e("without `|`", y ~ x1 | x2, d)
  e("at least one covariate", y ~ 1, d)
  e("not found in `data`: zz", y ~ zz, d)
  e("outcome on the left side", ~x1, d)
  e("not larger than 1", y ~ x1, d, phi = 2)
  e("between 0 and 1", y ~ x1, d, level = 95)
  e("0/1 outcome", y ~ x1, d, family = "binomial")
  e("numeric", as.character(y) ~ x1, d)
  e("no nonrespondents", y ~ x1, d[!is.na(d$y), ])
  suppressMessages(e("Missing totals: x1", y ~ x1, transform(d, x1 = ifelse(is.na(y), NA, x1))))
  e("constant among respondents", y ~ z, transform(d, z = 1))
  e("do not predict", y ~ z, data.frame(y = c(1, 2, 3, 1, 2, 3, NA), z = c(0, 0, 0, 1, 1, 1, 1)))
  e("do not predict", y ~ z, data.frame(y = c(0, 1, 0, 1, 0, 1, 0, 1, NA), z = rep(0:1, c(4, 5))))
  e("separate", high ~ z, transform(d, z = ifelse(is.na(y), 0, high)))
  expect_output(print(nmar_index(y ~ x1 + x2, d)), "SMUB +SMAB")
  expect_output(print(nmar_index(y ~ x1 + x2, d, level = 0.9)), "Union of the 90% intervals")
  expect_output(print(nmar_index(high ~ x1 + x2, d)), "MUBP")
  set.seed(2)
  expect_output(print(nmar_index(y ~ z, transform(d, z = rnorm(200)))), "weakly")
})
