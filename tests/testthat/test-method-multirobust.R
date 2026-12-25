# Method "multirobust": calibration to several pairs of models (Han, 2018).
nf <- function(...) NMAR:::nmar_fit(...)
fm <- function(...) NMAR:::fit_mean(...)

# Both models of pair 1 are correct by construction: y | x, R = 1 is N(m, 1) with
# m = 1 + x1 + x2 + x1^2 / 2 and P(R = 1 | y, x) = plogis(1 + .4 x2 - .5 y), so that
# nonrespondents have the mean m + .5.
mr_data <- function(n = 800, seed = 1) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  m <- 1 + x1 + x2 + x1^2 / 2
  r <- runif(n) < plogis(1 + .4 * x2 - .5 * m - .125)
  data.frame(y = ifelse(r, rnorm(n, m), NA), x1, x2, r, m)
}
pair <- function(response, outcome, ...) list(response = response, outcome = outcome, ...)
correct <- pair(~ x2 + y, ~ x1 + I(x1^2) + x2)
mr <- function(d, pairs = list(correct), calib = ~ x1 + I(x1^2) + x2, y = "y", B = 0, ...) {
  nf(reformulate(y, "r"), d, calib = calib, outcome = reformulate("1", y),
     method = "multirobust", pairs = pairs, B = B, ...)
}
three <- function(d, ...) {
  mr(d, list(correct, pair(~ x1 + y, ~ x1 + x2), pair(~ x1, ~ x2)), ...)
}

test_that("the weights solve the constrained problem of eq. (3.2)", {
  d <- mr_data(100)
  a <- three(d)
  o <- d[d$r, ]
  n1 <- nrow(o)
  p <- a$weights / nrow(d)
  # models and means written out: with a normal outcome and a logit link,
  # nonrespondents have the mean mu - gamma_y sigma^2
  f <- list(y ~ x1 + I(x1^2) + x2, y ~ x1 + x2, y ~ x2)
  g <- c(a$models[[1]]$response[["y"]], a$models[[2]]$response[["y"]], 0)
  A <- sapply(f, function(f) fitted(lm(f, o)))
  m <- sapply(1:3, function(k) {
    l <- lm(f[[k]], o)
    mean(predict(l, d) - ifelse(d$r, 0, g[k] * mean(residuals(l)^2)))
  })
  expect_equal(a$pairs$mean, m, tolerance = 1e-8)
  expect_equal(sum(p), 1, tolerance = 1e-9)
  expect_equal(colSums(p * A), m, tolerance = 1e-9, ignore_attr = TRUE)
  expect_true(all(p > 0))
  expect_equal(a$max_share, max(p))
  # general optimiser on the weights themselves: p = p0 + N u, constraints built in
  N <- qr.Q(qr(cbind(1, A)), complete = TRUE)[, -(1:4)]
  h <- function(u) {
    q <- p + drop(N %*% u)
    if (any(q <= 0)) 1e10 else -sum(log(q))
  }
  u0 <- optim(numeric(ncol(N)), function(u) sum((drop(p + N %*% u) - 1 / n1)^2))$par / 2
  expect_gt(h(u0), h(0 * u0))
  u <- optim(u0, h, function(u) -drop(crossprod(N, 1 / (p + drop(N %*% u)))),
             method = "BFGS", control = list(maxit = 1000, reltol = 1e-14))$par
  expect_equal(p + drop(N %*% u), p, tolerance = 1e-4)
  expect_equal(fm(a, ~y)$mean, sum(p * o$y))
})

test_that("the response models are estimated by calibration", {
  d <- mr_data()
  a <- three(d)
  k <- ~ x1 + I(x1^2) + x2
  expect_equal(a$models[[1]]$response,
               coef(nf(r ~ x2 + y, d, calib = k, reduce = "regression")), tolerance = 1e-6)
  b <- nf(r ~ x1 + y, d, calib = k, reduce = "regression")
  expect_equal(a$models[[2]]$response, coef(b), tolerance = 1e-6)
  expect_null(a$models[[3]]$response)                 # response at random
  expect_equal(names(coef(a)), paste0(rep(1:2, each = 3), ": ",
                                      c("(Intercept)", "y", "x2", "(Intercept)", "y", "x1")))
  expect_equal(unname(coef(a)[4:6]), unname(coef(b)[c(1, 3, 2)]), tolerance = 1e-6)
})

test_that("means of nonrespondents are those of the tilted distribution", {
  d <- mr_data(300)
  d$b <- as.numeric(d$y > 1)
  a <- mr(d, list(pair(~ x2 + b, ~ x1 + x2)), calib = ~ x1 + x2, y = "b",
          family = binomial())
  g <- coef(a)[["b"]]
  l <- predict(glm(b ~ x1 + x2, binomial, d), d)
  expect_equal(a$pairs$mean, mean(plogis(l - ifelse(d$r, 0, g))), tolerance = 1e-8)
  # probit link and gamma outcome, one unit at a time by integrate()
  d$z <- exp(d$y / 3)
  a <- mr(d, list(pair(~ x2 + z, ~ x1 + x2, gamma = c(.3, .1, .2))), calib = ~ x1 + x2,
          y = "z", link = "probit", family = Gamma("log"))
  f <- glm(z ~ x1 + x2, Gamma("log"), d, epsilon = 1e-14)
  mu <- exp(predict(f, d))
  k <- exp(a$models[[1]]$outcome[["log(shape)"]])
  e0 <- function(i) {
    w <- function(z) dgamma(z, k, k / mu[i]) * (1 / pnorm(.3 + .1 * d$x2[i] + .2 * z) - 1)
    q <- function(h) integrate(h, 0, 20 * mu[i], rel.tol = 1e-10)$value
    q(function(z) z * w(z)) / q(w)
  }
  m0 <- vapply(which(!d$r), e0, 0)
  expect_equal(a$pairs$mean, (sum(mu[d$r]) + sum(m0)) / 300, tolerance = 1e-6)
})

test_that("a correct pair is enough, wherever it stands", {
  skip_on_cran() # slow
  d <- mr_data(20000, 3)
  mu <- mean(d$m + ifelse(d$r, 0, .5))                # E(y | x, r)
  a <- three(d)
  b <- mr(d, list(pair(~ x1 + y, ~ x1 + x2), pair(~ x1, ~ x2), correct))
  expect_equal(fm(b, ~y)$mean, fm(a, ~y)$mean, tolerance = 1e-6)
  expect_lt(abs(fm(a, ~y)$mean - mu), .05)
  expect_gt(abs(a$pairs$mean[3] - mu), .1)
})

test_that("the mean follows a change of units", {
  d <- mr_data()
  m <- fm(three(d), ~y)$mean
  t <- transform(d, y = 100 * y - 7, x1 = 1e3 * x1, x2 = x2 / 50)
  expect_equal(fm(three(t), ~y)$mean, 100 * m - 7, tolerance = 1e-6)
  t <- d[nrow(d):1, ]
  expect_equal(fm(three(t), ~y)$mean, m, tolerance = 1e-8)
})

test_that("each pair can have its own link and family", {
  d <- mr_data()
  a <- mr(d, list(correct, pair(~ y + x2, ~ x1 + x2, link = "probit")), link = "cloglog")
  expect_equal(a$pairs$link, c("cloglog", "probit"))
  k <- ~ x1 + I(x1^2) + x2
  for (j in 1:2) {
    b <- nf(r ~ x2 + y, d, calib = k, reduce = "regression", link = a$pairs$link[j])
    expect_equal(a$models[[j]]$response, coef(b), tolerance = 1e-6)
    b <- mr(d, list(if (j == 1) correct else pair(~ y + x2, ~ x1 + x2)),
            link = a$pairs$link[j])
    expect_equal(a$pairs$mean[j], b$pairs$mean, tolerance = 1e-8)
  }
  d$z <- exp(d$y / 3)
  p <- pair(~ x2 + z, ~ x1 + x2)
  a <- mr(d, list(p, c(p, family = list(Gamma("log")))), calib = ~ x1 + x2, y = "z")
  expect_equal(a$pairs$family, c("gaussian", "Gamma"))
  expect_equal(a$models[[2]]$outcome[1:3], coef(glm(z ~ x1 + x2, Gamma("log"), d, epsilon = 1e-14)),
               tolerance = 1e-6)
})

test_that("names of the pairs are used in results and messages", {
  d <- mr_data()
  p <- list(main = correct, pair(~ x1 + y, ~ x1 + x2))
  a <- mr(d, p)
  expect_equal(rownames(a$pairs), c("main", "2"))
  expect_equal(names(a$models), c("main", "2"))
  expect_equal(names(coef(a))[c(2, 5)], c("main: y", "2: y"))
  expect_equal(a$weights, mr(d, unname(p))$weights)
  expect_equal(names(coef(mr(d, p[1]))), c("(Intercept)", "y", "x2"))
  expect_error(mr(d, list(main = correct, all = pair(~ x1 + I(x1^2) + x2 + y, ~ x1))),
               "pair \"all\". It needs a covariate")
  expect_error(mr(d, list(a = correct, a = correct)), "must differ")
})

test_that("the paper's simulation: means of pairs 2 and 4, with or without a solution", {
  # section 4 with n = 500: P(R = 1 | y, x) = plogis(y - 1 - x - x^2) is given. The
  # mean of pair 2 is below all predictions in about half of the samples.
  one <- function(seed) {
    set.seed(seed)
    x <- rnorm(500)
    y <- 1 + x + x^2 - log(runif(500)^(-1 / 2) - 1)
    d <- data.frame(x, y, r = runif(500) < plogis(y - 1 - x - x^2))
    d$y[!d$r] <- NA
    pap <- function(g) suppressWarnings(
      mr(d, list(pair(~ x + I(x^2) + y, ~ I(x^2), gamma = g)),
         calib = ~ x + I(x^2) + I(x^3)))
    f <- lm(y ~ I(x^2), d)
    s2 <- mean(residuals(f)^2)
    expect_equal(pap(c(2, 0, 0, -.2))$pairs$mean,
                 mean(predict(f, d) + ifelse(d$r, 0, .2 * s2)))
    ok <- mean(predict(f, d) - ifelse(d$r, 0, s2)) > min(fitted(f))
    expect_equal(pap(c(-1, -1, -1, 1))$converged, ok)
    ok
  }
  expect_setequal(vapply(1:8, one, TRUE), c(TRUE, FALSE))
})

test_that("standard errors come from a bootstrap of all steps", {
  d <- mr_data(400)
  a <- three(d, B = 25)
  set.seed(2)
  b <- suppressWarnings(fm(a, ~y))
  set.seed(2)
  e <- replicate(25, {
    i <- sample.int(400, replace = TRUE)
    f <- suppressWarnings(three(d[i, ]))
    if (f$converged) fm(f, ~y)$mean else NA
  })
  expect_equal(b$se, sd(e, na.rm = TRUE), tolerance = 1e-5)
})

test_that("a solution with nearly all weight on one respondent is found", {
  G <- list(list(a1 = c(-1e-4, 1:9), mean = 0))
  w <- NMAR:::.mr_weights(G)
  expect_equal(sum(w * G[[1]]$a1), 0, tolerance = 1e-9)
  expect_gt(w[1], .99)
})

test_that("no solution gives NA with the reason", {
  d <- mr_data()
  d$u <- rnorm(800)
  expect_warning(expect_warning(
    a <- mr(d, list(pair(~ x2 + y, ~ u))), "outside the range"), "not solved")
  expect_true(is.na(fm(a, ~y)$mean) && all(is.na(coef(a))))
  expect_equal(a$pairs$response, "y + x2")
  expect_true(is.na(a$pairs$mean))
  p <- list(list(a1 = c(0, 1, 2), mean = 1.9), list(a1 = c(0, 1, 2.1), mean = .1))
  expect_match(NMAR:::.mr_weights(p), "all pairs together")
  d$b <- as.numeric(d$x1 > 0)
  d$b[!d$r] <- NA
  expect_warning(expect_warning(
    mr(d, list(pair(~ x2 + b, ~ x1)), y = "b", family = binomial()), "separation"),
    "not solved")
})

test_that("what the method cannot do is an error", {
  d <- mr_data(300)
  d$w <- 1 + (d$x1 > 1)
  expect_error(mr(d, weights = "w"), "survey weights")
  expect_error(mr(d, variance = "finite"), "survey weights")
  expect_error(mr(d, calib = ~ x1 + x2, totals = c("(Intercept)" = 300, x1 = 0, x2 = 0)),
               "totals of the sample")
  # models that are not identified
  two <- function(response = ~ y + x2, outcome = ~ x1) {
    mr(d, list(correct, pair(response, outcome)))
  }
  expect_error(mr(d, list(correct, correct)), "different predictions")
  expect_error(mr(d, list(correct, pair(~ y, ~ x1 + x2), pair(~ y, ~ x1), pair(~ y, ~ x2))),
               "pair 4 is a linear")
  expect_error(two(outcome = ~ 1), "or constant")
  expect_error(two(~ x1 + I(x1^2) + x2 + y), "pair 2. It needs a covariate")
  # formulas
  expect_error(two("x1"), "one-sided")
  expect_error(two(~ 0 + x1), "have an intercept")
  expect_error(two(~ x1 + I(y^2)), "as in the main formula: y")
  expect_error(two(outcome = y ~ x1), "one-sided")
  expect_error(two(outcome = ~ y), "not the outcome")
  expect_error(mr(d, list()), "At least one pair")
  expect_error(mr(d, family = binomial()), "0/1")
  # covariates of nonrespondents
  k <- which(!d$r)[1]
  d$u <- replace(d$x1, k, NA)
  expect_error(two(outcome = ~ u), "covariates of all")
  expect_error(two(~ u + y), "must be observed")
  expect_error(fm(mr(d), ~x1), "only the mean of the outcome")
})

test_that("rounding errors do not hide a solution in which one weight is large", {
  d <- mr_data()
  z <- exp(d$y / 3)
  p <- pair(~ x2 + z, ~ x1 + x2)
  share <- vapply(1:30, function(j) {
    set.seed(j)
    d$z <- z * (1 + 1e-14 * rnorm(800))
    a <- suppressWarnings(mr(d, list(p, c(p, family = list(Gamma("log")))),
                             calib = ~ x1 + x2, y = "z"))
    if (a$converged) a$max_share else NA_real_
  }, 0)
  expect_equal(share, rep(share[1L], 30), tolerance = 1e-8)
  expect_gt(share[1L], .5)
})
