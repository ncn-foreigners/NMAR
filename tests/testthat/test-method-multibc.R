# Method "multibc": empirical likelihood with several response models.
nf <- function(...) NMAR:::nmar_fit(...)
fm <- function(...) NMAR:::fit_mean(...)

mbc_data <- function(n = 1000, seed = 1) {          # Cho, Kim and Qiu, 2025, RM2
  set.seed(seed)
  g <- function(n) {
    x1 <- rnorm(n, 1, sqrt(1 / 3))
    x2 <- rnorm(n, 1, sqrt(1 / 3))
    data.frame(x1, x2, y = .5 + x1 + .5 * x2 + rnorm(n, 0, sqrt(1 / 3)))
  }
  d <- g(n)
  v <- g(n / 10)
  d$r <- runif(n) < plogis(-.114 + .5 * d$x1 + .25 * d$y)
  d$y[!d$r] <- NA
  list(d = d, v = v)
}
three <- function(s, ..., B = 0) {
  nf(r ~ y, s$d, calib = ~ x1 + x2, outcome = y ~ x1 + x2, method = "multibc",
     response = list(~ x1 + y, ~ x2 + y, ~ x1 + x2), validation = s$v, B = B, ...)
}

test_that("the weights satisfy every constraint and the condition for W", {
  s <- mbc_data()
  a <- three(s)
  R <- s$d$r
  o <- s$d[R, ]
  p <- a$weights / 1000
  X <- list(cbind(1, o$x1, o$y), cbind(1, o$x2, o$y), cbind(1, o$x1, o$x2))
  pr <- sapply(1:3, function(k) plogis(drop(X[[k]] %*% a$models[[k]]) + a$shift[k]))
  expect_equal(sum(p), 1, tolerance = 1e-7)
  expect_equal(colSums(p * pr), rep(a$rate, 3), tolerance = 1e-7)
  expect_equal(colSums(p * o[c("x1", "x2")]), colMeans(s$d[c("x1", "x2")]),
               tolerance = 1e-7)
  # maximum: no feasible direction improves sum(log p) + n0 log(1 - W)
  A <- cbind(1, pr[, 1] - pr[, 2], pr[, 1] - pr[, 3], o$x1, o$x2)
  N <- qr.Q(qr(A), complete = TRUE)[, -(1:5)]
  grad <- 1 / p - sum(!R) * pr[, 1] / (1 - a$rate)
  expect_lt(max(abs(crossprod(N, grad))), 1e-5 * max(1 / p))
})

test_that("the shifted models have the mean response rate of the sample", {
  s <- mbc_data(300)
  a <- three(s)
  nu <- lm(y ~ x1 + x2, s$v)
  sg <- sqrt(mean(residuals(nu)^2))
  g <- a$models[[1]]
  m <- predict(nu, s$d)
  pbar <- mapply(function(m, x1) integrate(function(y)
    plogis(g[1] + a$shift[1] + g[2] * x1 + g[3] * y) * dnorm(y, m, sg),
    m - 9 * sg, m + 9 * sg, rel.tol = 1e-10)$value, m, s$d$x1)
  expect_equal(mean(pbar), mean(s$d$r), tolerance = 1e-7)
  expect_equal(unname(a$outcome), unname(c(coef(nu), sg)))
})

test_that("models are estimated by calibration and by maximum likelihood", {
  s <- mbc_data()
  a <- three(s)
  b <- coef(nf(r ~ x1 + y, s$d, calib = ~ x1 + x2))
  expect_equal(a$models[[1]], b, tolerance = 1e-6)
  m <- coef(glm(r ~ x1 + x2, binomial, s$d))
  expect_equal(a$models[[3]], m, tolerance = 1e-6)
  # one vector: intercept, outcome, covariates of each model
  expect_equal(coef(a)[1:3], setNames(b[c(1, 3, 2)], c("1: (Intercept)", "1: y", "1: x1")),
               tolerance = 1e-6)
  expect_equal(coef(a)[7:9], setNames(m, paste0("3: ", names(m))), tolerance = 1e-6)
})

test_that("each response model can have its own link", {
  s <- mbc_data()
  a <- three(s, links = c("probit", "logit", "cloglog"))
  expect_equal(a$response$link, c("probit", "logit", "cloglog"))
  expect_equal(a$models[[1]], coef(nf(r ~ x1 + y, s$d, calib = ~ x1 + x2, link = "probit")),
               tolerance = 1e-6)
  o <- s$d[s$d$r, ]
  p <- a$weights / 1000
  g <- mapply("+", a$models, lapply(a$shift, function(v) c(v, 0, 0)), SIMPLIFY = FALSE)
  pr <- cbind(pnorm(drop(cbind(1, o$x1, o$y) %*% g[[1]])),
              plogis(drop(cbind(1, o$x2, o$y) %*% g[[2]])),
              -expm1(-exp(drop(cbind(1, o$x1, o$x2) %*% g[[3]]))))
  expect_equal(colSums(p * pr), rep(a$rate, 3), tolerance = 1e-7)
  expect_equal(three(s, links = "probit")$weights, three(s, link = "probit")$weights)
  expect_error(three(s, links = c("logit", "probit")), "one for each of the 3")
})

test_that("the mean follows a change of units of the outcome", {
  s <- mbc_data()
  m <- fm(three(s), ~y)$mean
  expect_lt(abs(m - 2), .12)
  t <- s
  t$d$y <- 100 * t$d$y - 7
  t$v$y <- 100 * t$v$y - 7
  expect_equal(fm(three(t), ~y)$mean, 100 * m - 7, tolerance = 1e-6)
})

test_that("standard errors come from a bootstrap of all steps", {
  s <- mbc_data(500)
  a <- three(s, B = 30)
  set.seed(2)
  b <- suppressWarnings(fm(a, ~y))
  set.seed(2)
  expect_equal(suppressWarnings(fm(a, ~y))$se, b$se)
  expect_gt(b$se, .02)
  expect_lt(b$se, .3)
})

test_that("weights without a solution are not returned", {
  expect_null(NMAR:::.mbc_el(cbind(1:5)))                      # zero outside the hull
  pr <- cbind(c(.2, .3, .4), c(.5, .6, .7))                    # no common W
  expect_null(NMAR:::.mbc_final(pr, matrix(c(-1, 0, 1)), 2))
})

test_that("what the method cannot do is an error", {
  s <- mbc_data(300)
  f <- function(d = s$d, ..., response = ~ x1 + y) {
    nf(r ~ y, d, calib = ~ x1 + x2, outcome = y ~ x1 + x2, method = "multibc",
       response = response, ...)
  }
  expect_error(f(), "needs `validation`")
  d <- transform(s$d, w = 1 + (x1 > 1))
  expect_error(f(d, weights = "w", validation = s$v), "survey weights")
  expect_error(f(validation = s$v, family = poisson()), "normal outcome model")
  expect_error(f(validation = s$v, totals = c("(Intercept)" = 300, x1 = 300, x2 = 300)),
               "totals of the sample")
  expect_error(f(validation = s$v, response = list(~ y, ~ 0 + x2)), "have an intercept")
  expect_error(f(validation = s$v, response = ~ x2 + I(y^2)), "as in the main formula: y")
  expect_error(f(validation = s$v, response = y ~ x2), "one-sided")
  expect_error(f(validation = s$v, response = list()), "At least one")
  expect_error(f(validation = s$v, response = list(a = ~ y, a = ~ x1)), "must differ")
  expect_error(f(validation = s$v, response = ~ y + x1 + x2), "not identified")
})

test_that("the authors' results for single samples are reproduced", {
  # github.com/SeonghunCho/MBC-Nonignorable, output/res_sim1, seeds 1235 and 1236,
  # RM1. They fix the error variance at its true value, hence the tolerance.
  one <- function(seed) {
    set.seed(seed)
    n <- 2000
    s <- sqrt(1 / 3)
    g <- function(n) {
      x1 <- 1 + rnorm(n, 0, s)
      x2 <- 1 + rnorm(n, 0, s)
      data.frame(x1, x2)
    }
    d <- g(n)
    d$y <- .5 + d$x1 + .5 * d$x2 + rnorm(n, 0, s)
    d$r <- runif(n) <= plogis(.879 + .5 * d$x1 - .5 * d$x2)
    v <- g(n / 10)
    v$y <- .5 + v$x1 + .5 * v$x2 + rnorm(n / 10, 0, s)
    d$y[!d$r] <- NA
    fm(three(list(d = d, v = v)), ~y)$mean
  }
  expect_lt(abs(one(1235) - 1.98388), 2e-4)
  expect_lt(abs(one(1236) - 1.98219), 1e-3)
})

test_that("weights are found if one respondent takes most of them", {
  for (j in list(c(1009964, 3), c(4000546, 2), c(3008125, 2))) {
    set.seed(j[1L])
    A <- matrix(rnorm(12 * j[2L]), 12)
    w <- rexp(12)^4
    w[1L] <- sum(w) * 20                           # these weights solve the constraints
    G <- t(t(A) - colSums(w * A) / sum(w))
    f <- .mbc_el(G)
    expect_false(is.null(f))
    expect_lt(max(abs(colSums(f$p * G))), 1e-9)
    expect_equal(sum(f$p), 1)
    expect_gte(sum(log(f$p)), sum(log(w / sum(w))))
  }
})
