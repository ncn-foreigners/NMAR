# Semiparametric response model: logit p = g(b) + gamma y, g unknown
semi_data <- function(n = 600, seed = 1) {
  set.seed(seed)
  d <- data.frame(u = rnorm(n), t = rnorm(n), z = rnorm(n), a = sample(c("k", "l", "m"), n, TRUE),
                  w = runif(n, 1, 4), st = rep(1:4, length.out = n))
  d$g <- 1 + 1.2 * sin(2 * d$u)
  d$y0 <- d$g + 0.8 * d$z + rnorm(n)
  d$y <- ifelse(runif(n) < plogis(d$g - 0.5 * d$y0), d$y0, NA)
  d
}
semi <- function(f, d, ...) nmar(f, d, method = method_semiparametric(...))

test_that("without covariates of the response model it is the score of Morikawa and Kim", {
  d <- semi_data()
  for (D in list(d, survey::svydesign(~1, strata = ~st, weights = ~w, data = d))) {
    a <- semi(y ~ z + u, D)
    b <- nmar(y ~ z + u, D, method = method_exptilt("morikawa"))
    if (is.data.frame(D)) expect_equal(a$y_hat, b$y_hat, tolerance = 1e-5)
    # with weights the working models differ: method_exptilt() fits it without weights
    expect_equal(a$y_hat, b$y_hat, tolerance = 0.01)
    expect_equal(a$se, b$se, tolerance = 0.1)
    expect_equal(coef(a)[["y"]], coef(b)[["y"]], tolerance = 0.05)
  }
})

test_that("categories: the equations and standard errors computed by hand", {
  d <- semi_data()
  f <- semi(y ~ z | a, d, variance = "superpopulation")
  R <- !is.na(d$y)
  g <- coef(f)[["y"]]
  y <- ifelse(R, d$y, 0)
  # odds of nonresponse, so that weights 1 / p add up to the size of each category
  al <- ave(as.numeric(!R), d$a, FUN = sum) / ave(R * exp(-g * y), d$a, FUN = sum)
  O <- al * exp(-g * y) * R
  expect_equal(as.numeric(tapply(R * (1 + O), d$a, sum)), as.numeric(table(d$a)))
  expect_equal(as.numeric(weights(f, scale = "population")), (1 + O)[R], tolerance = 1e-7)
  expect_equal(f$diagnostics$response_function$g, -log(al), tolerance = 1e-7)
  # calibration function: conditional moments of a normal working model by integration
  X <- model.matrix(~ z + a, d)
  b <- lm.fit(X[R, ], y[R])
  mu <- drop(X %*% b$coefficients)
  s <- sqrt(mean(b$residuals^2))
  E <- function(h) vapply(seq_along(mu), function(i) {
    stats::integrate(function(v) h(al[i] * exp(-g * v), v) * dnorm(v, mu[i], s), mu[i] - 12, mu[i] + 12,
                     rel.tol = 1e-10)$value
  }, 0)
  T0 <- E(function(o, v) o)
  T1 <- E(function(o, v) o * v)
  D <- E(function(o, v) o + o^2)
  D1 <- E(function(o, v) (o + o^2) * v)
  m0 <- function(v) ave(v * !R, d$a, FUN = sum) / ave(as.numeric(!R), d$a, FUN = sum)
  m <- (T1 - m0(T1 / D) / m0(T0 / D) * T0) / D
  expect_lt(abs(sum((R * (1 + O) - 1) * m)), 1e-5)
  e0 <- function(v) ave(O * v, d$a, FUN = sum) / ave(O, d$a, FUN = sum)
  q <- D1 / D
  q <- q + e0(y - q) / e0(T0 / D) * T0 / D
  est <- mean(R * (1 + O) * y + (1 - R * (1 + O)) * q)
  expect_equal(f$y_hat, est, tolerance = 1e-6)
  dev <- (y - e0(y)) * R
  A <- sum(O * dev * m)
  k <- -sum(O * dev * (y - q)) / A
  a <- (1 + O)[R]
  G <- (y - q + k * m)[R]
  expect_equal(f$se, sqrt(sum(a * (a - 1) * G^2 + a * (y[R] - est)^2)) / nrow(d), tolerance = 1e-6)
  expect_equal(sqrt(f$model$vcov[1, 1]), sqrt(sum(a * (a - 1) * m[R]^2)) / A, tolerance = 1e-6)
})

test_that("kernel means equal direct sums", {
  set.seed(2)
  n <- 80
  w <- runif(n, 1, 3)
  cell <- rep(1:2, c(50, 30))
  M <- cbind(rnorm(n), 1)
  for (d in 1:2) {
    u <- matrix(runif(n * d), n)
    s <- .semi_smoother(u, cell, w, 0.1)
    K <- outer(seq_len(n), seq_len(n), Vectorize(function(i, j) {
      (cell[i] == cell[j]) * exp(-sum((u[i, ] - u[j, ])^2) / 0.02)
    }))
    # linear interpolation between 5 points for each bandwidth
    expect_equal(s$S(M), K %*% (w * M), tolerance = 0.03, info = d)
    expect_equal(s$count(rep(1, n)), rowSums(K), tolerance = 0.03, info = d)
  }
  s <- .semi_smoother(matrix(0, n, 0), cell, w)
  expect_equal(s$S(M)[c(1, 60), ], rowsum(w * M, cell), ignore_attr = TRUE)
  # default bandwidth: 8 respondents or nonrespondents under the kernel if they are few
  b <- list(ranks = cbind(runif(600)), cell = rep(1:2, c(500, 100)))
  R <- c(rep(1:0, 250), rep(1:0, c(90, 10))) == 1
  expect_equal(.semi_bandwidth(b, R), c(0.12 * 500^-0.2, 0.8 / 2.5))
  # mid-ranks with weights and ties
  expect_equal(.semi_rank(c(5, 1, 5), c(1, 2, 1)), c(3, 1, 3) / 4)
})

test_that("derivatives of the equation and of the mean", {
  d <- semi_data(1500)
  f <- semi(y ~ z + u | u + a, d)$extra$fit
  g <- f$coefficients[[1]]
  h <- 1e-4
  # A ignores derivatives of m, which have mean zero
  o <- f$o
  U <- function(k) {
    e <- .semi_at(o, k)
    sum(o$w * (e$O - !o$R) * f$e$m)
  }
  expect_equal(-(U(g + h) - U(g - h)) / (2 * h), f$e$A, tolerance = 0.01)
  expect_equal(sum(o$w * (f$e$O - !o$R) * f$e$m) / sum(o$w), 0, tolerance = 1e-8)
})

test_that("the result does not depend on monotone transformations, units or order", {
  d <- semi_data()
  f <- semi(y ~ z + u | u, d)
  # exp(u) has the same ranks, and functions of u left of | change nothing
  f2 <- semi(y ~ z + u | exp(u), d)
  expect_equal(c(f2$y_hat, f2$se, coef(f2)), c(f$y_hat, f$se, coef(f)))
  expect_equal(semi(y ~ z | u, d)$y_hat, f$y_hat)
  expect_identical(f2$diagnostics$instruments, "z")
  d3 <- transform(d, y = 10 * y + 3)[sample(nrow(d)), ]
  f3 <- semi(y ~ z + u | u, d3)
  expect_equal(c(f3$y_hat, f3$se), c(10 * f$y_hat + 3, 10 * f$se), tolerance = 1e-6)
  expect_named(f$diagnostics$response_function, c("u", "g"))
})

test_that("weights, designs and binary outcomes", {
  d <- semi_data()
  one <- survey::svydesign(~1, weights = ~w, data = d)
  a <- semi(y ~ z + u | u, one)
  b <- nmar(y ~ z + u | u, d, method = method_semiparametric(), weights = d$w)
  expect_equal(c(a$y_hat, a$se), c(b$y_hat, b$se))
  # units repeated instead of weights
  d$k <- rep(1:2, length.out = nrow(d))
  long <- d[rep(seq_len(nrow(d)), d$k), ]
  e <- method_semiparametric(bandwidth = 0.05)
  a <- nmar(y ~ z + u | u, survey::svydesign(~1, weights = ~k, data = d), method = e)
  b <- nmar(y ~ z + u | u, long, method = e)
  expect_equal(a$y_hat, b$y_hat, tolerance = 1e-6)
  d$b <- as.numeric(d$y > 1)
  f <- semi(b ~ z + u | u, d)
  expect_output(print(f), "logit working model")
  expect_true(f$y_hat > 0 && f$y_hat < 1)
  # with categories the working model is logistic regression
  f <- semi(b ~ z | a, d)
  mu <- predict(glm(b ~ z + a, binomial, d), d, type = "response")
  expect_equal(f$extra$fit$o$mu, unname(mu), tolerance = 1e-6)
})

test_that("a design calibrated to population totals", {
  d <- semi_data()
  des <- survey::svydesign(~1, weights = ~w, data = d)
  tot <- c("(Intercept)" = 1600, z = 30, al = 500, am = 560)
  cal <- survey::calibrate(des, ~ z + a, tot, calfun = "raking")
  f <- semi(y ~ z | a, cal)
  # the final weights reproduce the totals of the categories
  R <- !is.na(d$y)
  a <- as.numeric(weights(f, scale = "population"))
  expect_equal(as.numeric(tapply(a, d$a[R], sum)), c(540, 500, 560), tolerance = 1e-6)
  # the standard error is that of the influence values, seen as a variable of the design
  x <- f$extra$fit$input
  e <- f$extra$fit$e
  o <- f$extra$fit$o
  q <- e$q + ave(o$w * e$O * (o$y - e$q), d$a, FUN = sum) / ave(o$w * e$O * e$h0, d$a, FUN = sum) * e$h0
  k <- -sum(o$w * e$O * e$dev * (o$y - q)) / e$A
  ip <- R * (1 + e$O)
  psi <- ip * (o$y - q + k * e$m) + q - k * e$m
  psi <- (psi - weighted.mean(psi, x$w)) / sum(x$w)
  v <- as.numeric(vcov(survey::svytotal(~psi, update(cal, psi = psi))))
  expect_equal(f$se^2, v, tolerance = 1e-8)
  expect_lt(f$se, semi(y ~ z | a, des)$se)
})

test_that("print, unusable input and tools", {
  d <- semi_data()
  f <- semi(y ~ z + u + a | u + a, d)
  expect_output(print(f), "logit, y + g(u, a)", fixed = TRUE)
  expect_output(print(summary(f)), "Std. Error")
  expect_length(f$diagnostics$bandwidth, 3)
  expect_error(semi(y ~ z + u | u + t + w, d), "At most two continuous covariates")
  expect_error(semi(y ~ z + u | poly(u, 2), d), "without splines or polynomials")
  for (f in list(y ~ u | u, y ~ u + I(u^2) | u, y ~ u | exp(u), y ~ u:t | u + t)) {
    expect_error(semi(f, d), "not identified", info = deparse(f))
  }
  few <- d
  few$y[-which(!is.na(d$y))[1:4]] <- NA
  expect_error(semi(y ~ z + u | u, few), "Too few respondents")
  for (b in list(0, -1, 2, NA, "a", c(0.1, 0.2))) expect_error(method_semiparametric(b), "bandwidth")
  d2 <- d
  d2$y[d2$a == "k" & d2$st == 2] <- NA
  expect_error(semi(y ~ z | a + factor(st), d2), "no respondents with a = k, factor(st) = 2", fixed = TRUE)
  d2 <- d
  d2$z[which(is.na(d$y))[1]] <- NA
  expect_error(semi(y ~ z + u | u, d2), "missing values in z")
  expect_error(nmar_diagnostics(semi(y ~ z | a, d)), "method_semiparametric()", fixed = TRUE)
  d2 <- d
  d2$y[d2$u > 0.5] <- NA
  expect_warning(semi(y ~ z + u | u, d2), "fewer than 3 respondents with similar values of u")
})

test_that("several solutions, no solution and one large weight", {
  fit <- function(seed) {
    set.seed(seed)
    z <- rnorm(80)
    y <- z + rnorm(80)
    y[runif(80) > plogis(1.5 - 1.2 * y)] <- NA
    semi(y ~ z | a, data.frame(y, z, a = rep(c("k", "l"), 40)))
  }
  expect_warning(f <- fit(28), "several solutions")
  r <- f$diagnostics$roots
  expect_gt(nrow(r), 1)
  expect_equal(coef(f)[["y"]], r[which.min(abs(r))])
  o <- f$extra$fit$o
  for (g in r) {
    e <- .semi_at(o, g)
    expect_lt(abs(e$U), 1e-7)
    expect_gt(e$A, 0)
  }
  expect_output(print(f), "several solutions")
  expect_warning(f <- fit(4), "not solved")
  expect_true(is.na(f$y_hat))
  expect_output(print(f), "the equations have no solution")
  expect_warning(f <- fit(6), "% of the total weight")
  expect_gt(max(weights(f)) / sum(weights(f)), 0.1)
})
