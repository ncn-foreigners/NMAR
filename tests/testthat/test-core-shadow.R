# Confidence set under the linear shadow model, design-based BIC

quiet <- function(e) suppressWarnings(suppressMessages(e))

nh_data <- function(b, n = 1500, seed = 1) {
  set.seed(seed)
  y <- rnorm(n, 1)
  z <- b * y + rnorm(n)
  R <- runif(n) < plogis(0.3 + 0.5 * y)
  list(y = y, z = z, R = R, d = data.frame(z, y = ifelse(R, y, NA)))
}

# Closed form for one shadow variable without covariates: totals of the sample
# (own) or known mean of z; variance of (Nakano and Hoshino, 2026).
fieller <- function(s, own) {
  n <- length(s$z)
  X <- cbind(1, s$y[s$R])
  Mi <- solve(crossprod(X) / n)
  ab <- Mi %*% crossprod(X, s$z[s$R]) / n
  r <- s$z[s$R] - drop(X %*% ab)
  U <- X %*% Mi
  q <- t <- numeric(n)
  q[s$R] <- r * U[, 1]
  t[s$R] <- r * U[, 2]
  A0 <- (if (own) s$z - mean(s$z) else 0) - q
  c2 <- qchisq(0.95, 1)
  g <- mean(s$z) - ab[1]
  b <- ab[2]
  A <- n * b^2 - c2 * mean(t^2)
  B <- -2 * n * g * b + 2 * c2 * mean(A0 * t)
  C <- n * g^2 - c2 * mean(A0^2)
  if (A <= 0) return(c(-Inf, Inf))
  (-B + c(-1, 1) * sqrt(B^2 - 4 * A * C)) / (2 * A)
}

test_that("one shadow variable: closed form", {
  for (b in c(0.4, 0.15)) {
    s <- nh_data(b)
    f <- quiet(ps_nmar(y ~ z, ~ 1, s$d, "sample", model = "respondents"))
    a <- nmar_weak_ci(f, assume = "shadow")
    expect_equal(unname(a$mean[1, ]), fieller(s, TRUE), tolerance = 1e-6)
    tt <- c("(Intercept)" = nrow(s$d), z = sum(s$z))
    f <- quiet(ps_nmar(y ~ z, ~ 1, s$d, tt, model = "respondents", sampling = "wr"))
    k <- nmar_weak_ci(f, assume = "shadow")
    expect_equal(unname(k$mean[1, ]), fieller(s, FALSE), tolerance = 1e-6)
    expect_equal(k$estimate[["mean"]], a$estimate[["mean"]])
    m <- lm(z ~ y, s$d)
    expect_equal(a$estimate[["mean"]], unname((mean(s$z) - coef(m)[1]) / coef(m)[2]))
  }
})

test_that("irrelevant covariates: unbounded set and agreement with the Wald test", {
  s <- nh_data(0, seed = 2)
  f <- quiet(ps_nmar(y ~ z, ~ 1, s$d, "sample", model = "respondents",
                     control = ps_control(multistart = FALSE)))
  a <- nmar_weak_ci(f, assume = "shadow")
  expect_true(any(is.infinite(a$mean)))
  expect_gt(a$relevance[["p.value"]], 0.05)
  expect_true(is.na(a$estimate[["gamma_y"]]))
  expect_output(print(a), "Unbounded")
  expect_error(nmar_weak_ci(f, assume = "shadow", range = c(-1, 1)), "range")
})

test_that("the estimator is the calibration estimator with linear weights", {
  set.seed(3)
  n <- 1200
  v <- rbinom(n, 1, 0.4)
  y <- rnorm(n, 1 + 0.5 * v)
  z <- 0.3 + 0.6 * y + 0.4 * v + rnorm(n)
  w <- runif(n, 1, 5)
  R <- runif(n) < plogis(0.3 + 0.5 * y)
  d <- data.frame(v, z, w, y = ifelse(R, y, NA))
  C <- cbind(1, v, z)
  Tt <- colSums(C * w)
  f <- ps_nmar(y ~ v + z, ~ v, d, setNames(Tt, c("(Intercept)", "v", "z")),
               weights = "w", model = "respondents", imputation = "mean")
  a <- nmar_weak_ci(f, assume = "shadow")
  u <- cbind(1, v, y)[R, ]
  lam <- solve(crossprod(C[R, ] * w[R], u), Tt - colSums(C[R, ] * w[R]))
  expect_equal(a$estimate[["mean"]], sum(w[R] * (1 + u %*% lam) * y[R]) / sum(w),
               tolerance = 1e-10)
})

test_that("several shadow variables, designs and external totals", {
  skip_if_not_installed("survey")
  set.seed(6)
  m <- 80
  n <- m * 12
  d <- data.frame(cl = rep(1:m, each = 12), v = rbinom(n, 1, 0.5), w = 25)
  y <- rnorm(n, 1 + 0.4 * d$v) + rep(rnorm(m, 0, 0.2), each = 12)
  d$z1 <- 0.4 * y + rnorm(n)
  d$z2 <- 0.3 * y + 0.2 * d$v + rnorm(n)
  d$y <- ifelse(runif(n) < plogis(0.3 + 0.5 * y), y, NA)
  D <- survey::svydesign(ids = ~cl, weights = ~w, data = d)
  D1 <- survey::svydesign(ids = ~1, weights = ~w, data = d)
  g <- function(...) quiet(ps_nmar(y ~ v + z1 + z2, ~ v, ..., imputation = "mean",
                                   model = "respondents"))
  a <- nmar_weak_ci(g(D, "sample"), assume = "shadow")
  expect_equal(a$df, 2)
  # the statistic at a point equals h'W^{-1}h computed from its definition
  s <- a$mean[1, ]
  expect_true(all(is.finite(s)) && s[1] < a$estimate[["mean"]] && a$estimate[["mean"]] < s[2])
  t0 <- s[1]
  r <- !is.na(d$y)
  X <- cbind(1, d$v, d$y)[r, ]
  M <- crossprod(X)
  B <- solve(M, crossprod(X, as.matrix(d[r, c("z1", "z2")])))
  e <- as.matrix(d[r, c("z1", "z2")]) - X %*% B
  psi <- as.matrix(d[c("z1", "z2")]) - cbind(1, d$v, t0) %*% B
  h <- colSums(psi)
  tau <- c(n, sum(d$v), n * t0)
  psi[r, ] <- psi[r, ] - e * drop(X %*% solve(M, tau))
  V <- vcov(survey::svytotal(psi, D)) / 25^2
  k <- 79
  expect_equal(sum(h * solve(V, h)), k * 2 / (k - 1) * qf(0.95, 2, k - 1), tolerance = 1e-5)
  # with replacement, one element per PSU: analytic variance
  a1 <- nmar_weak_ci(g(D1, "sample"), assume = "shadow")
  a2 <- nmar_weak_ci(g(d, "sample", weights = "w", sampling = "wr"), assume = "shadow")
  expect_equal(a1$mean, a2$mean, tolerance = 0.01)
  # external totals widen the set
  To <- colSums(cbind("(Intercept)" = 1, v = d$v, z1 = d$z1, z2 = d$z2)) * 25
  b0 <- nmar_weak_ci(g(D, To), assume = "shadow")
  b1 <- nmar_weak_ci(g(D, nmar_totals(To, c(0, (0.05 * To[-1])^2))), assume = "shadow")
  expect_gt(diff(b1$mean[1, ]), 1.1 * diff(b0$mean[1, ]))
  pdf(NULL)
  expect_identical(plot(b1), b1)
  dev.off()
})

test_that("RESET detects curvature; binary targets are truncated", {
  s <- nh_data(0.4)
  s$d$z2 <- exp(s$y) / 2 + rnorm(length(s$y))
  g <- function(o) nmar_weak_ci(quiet(ps_nmar(o, ~ 1, s$d, "sample", model = "respondents")),
                         assume = "shadow")
  expect_gt(g(y ~ z)$reset[["p.value"]], 0.01)
  b <- g(y ~ z2)
  expect_lt(b$reset[["p.value"]], 1e-4)
  expect_output(print(b), "do not use")
  s$d$b <- as.numeric(s$d$y > 1)
  f <- quiet(ps_nmar(b ~ z, ~ 1, s$d, "sample", model = "respondents", family = binomial()))
  a <- nmar_weak_ci(f, assume = "shadow")
  expect_true(all(a$mean >= 0 & a$mean <= 1))
  expect_null(a$reset)                           # linear by construction
})

test_that("design-based BIC", {
  skip_on_cran() # slow
  skip_if_not_installed("survey")
  set.seed(8)
  m <- 80
  n <- m * 20
  d <- data.frame(cl = rep(1:m, each = 20), x = rnorm(n), w = 30)
  d$h <- rnorm(n) + rep(rnorm(m), each = 20)
  d$y <- d$x + 0.3 * d$h + rnorm(n)
  d$y[runif(n) > plogis(0.6 + 0.3 * d$h + rep(rnorm(m, 0, 0.4), each = 20))] <- NA
  D <- survey::svydesign(ids = ~cl, weights = ~w, data = d)
  f <- quiet(ps_nmar(y ~ x + h, ~ h, D, "sample", imputation = "mean"))
  s <- nmar_select(f)
  expect_equal(s$maximal, "with y, y^2")
  expect_equal(s$table["with y, y^2", "BIC"], 0)
  expect_true(all(is.finite(s$table$BIC)))
  expect_output(print(s), "BIC diff")
  # one omitted parameter: Wald statistic and n / design effect
  t2 <- nmar_select(f, a = ~ h, b = ~ h + .y)
  i0 <- quiet(ps_nmar(y ~ x + h, ~ h, d, "sample", weights = "w", imputation = "mean"))
  ll <- nmar_select(i0, a = ~ h, b = ~ h + .y, data = d)
  # W ~ LR / deff, so BIC = LR / deff - log(n / deff)
  de <- n / t2$table["a", "n_eff"]
  lr <- ll$tests$LR
  expect_equal(t2$table["a", "BIC"], lr / de - log(n / de), tolerance = 0.05)
  expect_equal(t2$tests$scale, de, tolerance = 1e-6)
  # candidates without a common largest model
  u <- nmar_select(f, ~ h + x, ~ h + .y)
  expect_true(all(is.na(u$table$BIC)))
  expect_null(u$maximal)
  expect_output(print(u), "No BIC")
})
