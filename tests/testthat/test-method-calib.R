nf <- function(...) NMAR:::nmar_fit(...)
fm <- function(...) NMAR:::fit_mean(...)

calib_data <- function(n = 1500, seed = 4) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  x3 <- rnorm(n)
  y <- 1 + .5 * x1 + .8 * x2 + .4 * x3 + rnorm(n, 0, .8)
  r <- runif(n) < plogis(.9 + .3 * x1 - .5 * y)
  w <- runif(n, 2, 6)
  data.frame(y = ifelse(r, y, NA), x1, x2, x3, responded = as.numeric(r), w,
             h = rep(1:5, length.out = n))
}

test_that("as many totals as parameters: the EL engine and the prototype agree", {
  set.seed(4)
  n <- 1500
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + .5 * x1 + .8 * x2 + rnorm(n, 0, .8)
  r <- runif(n) < plogis(.9 + .3 * x1 - .5 * y)
  d <- data.frame(y = ifelse(r, y, NA), x1, x2, responded = as.numeric(r))
  a <- nf(responded ~ y + x1, d, calib = ~ x1 + x2)
  m <- fm(a, ~y)
  expect_equal(m$mean, 0.995046, tolerance = 1e-6)          # EL engine of 0.2.0
  el <- suppressWarnings(nmar(y ~ x1 + x2 | x1, d, el_engine(variance_method = "none")))
  expect_equal(m$mean, unname(el$y_hat), tolerance = 1e-6)
  # the weights reproduce the totals
  R <- d$responded == 1
  expect_equal(colSums(a$weights * cbind(1, d$x1, d$x2)[R, ]),
               c(n, sum(d$x1), sum(d$x2)), tolerance = 1e-8)
})

test_that("Chang-Kott equals the core of psnmar, coefficients and variances", {
  d <- calib_data()
  tot <- c("(Intercept)" = 6000, x1 = 30, x2 = -40, x3 = 20)
  for (nm in c("known", "sample")) {
    T0 <- if (nm == "known") tot else "sample"
    a <- nf(responded ~ x1 + y, d, calib = ~ x1 + x2 + x3, totals = T0,
            weights = "w", reduce = "gmm")
    p <- suppressMessages(NMAR:::ps_nmar(y ~ x1 + x2 + x3, ~x1, d, pop_totals = T0,
      weights = "w", method = "chang_kott", imputation = "mean"))
    g <- p$coefficients$response
    expect_equal(unname(coef(a)), unname(g), tolerance = 1e-6)
    i <- grep("^resp:", rownames(p$vcov))
    expect_equal(unname(a$vcov), unname(p$vcov[i, i]), tolerance = 1e-5)
  }
})

test_that("Chang-Kott is the default with more totals than parameters", {
  d <- calib_data()
  f <- function(...) nf(responded ~ x1 + y, d, calib = ~ x1 + x2 + x3, ...)
  expect_equal(coef(f()), coef(f(reduce = "gmm")))
  expect_gt(max(abs(coef(f()) - coef(f(reduce = "regression")))), 1e-6)
})

test_that("the regression version solves the equations of Kott and Liao (11)", {
  d <- calib_data()
  R <- d$responded == 1
  a <- nf(responded ~ x1 + y, d, calib = ~ x1 + x2 + x3, reduce = "regression")
  z <- predict(lm(y ~ x1 + x2 + x3, d), d)       # prediction among respondents
  h <- function(g) {
    w <- 1 + exp(-(g[1] + g[2] * d$x1 + g[3] * ifelse(R, d$y, 0)))
    c(sum(w[R]) - nrow(d), sum((w * d$x1)[R]) - sum(d$x1), sum((w * z)[R]) - sum(z))
  }
  expect_lt(max(abs(h(coef(a)))), 1e-6)
  # the same calibration variable by hand, one total per parameter
  d$z <- z
  b <- nf(responded ~ x1 + y, d, calib = ~ x1 + z)
  expect_equal(coef(a), coef(b), tolerance = 1e-7)
  expect_equal(a$vcov, b$vcov, tolerance = 1e-6)
  expect_equal(fm(a, ~y), fm(b, ~y), tolerance = 1e-6)
})

test_that("standard errors under a design equal those of the core", {
  skip_if_not_installed("survey")
  d <- calib_data()
  des <- survey::svydesign(ids = ~1, strata = ~h, weights = ~w, data = d)
  a <- nf(responded ~ x1 + y, des, calib = ~ x1 + x2)
  p <- suppressMessages(NMAR:::ps_nmar(y ~ x1 + x2, ~x1, des, pop_totals = "sample",
                                       method = "chang_kott", imputation = "mean"))
  expect_equal(fm(a, ~y)$mean, unname(p$estimates["Y1"]), tolerance = 1e-7)
  expect_equal(fm(a, ~y)$se, unname(p$se["Y1_sandwich"]), tolerance = 1e-6)
})

test_that("functions of the outcome, several outcomes and factors are allowed", {
  d <- calib_data()
  d$inc <- exp(d$y)
  a <- nf(responded ~ log(inc) + x1, d, calib = ~ x1 + x2)
  b <- nf(responded ~ y + x1, d, calib = ~ x1 + x2)
  expect_equal(unname(coef(a)), unname(coef(b)), tolerance = 1e-8)
  d$cat <- cut(d$y, c(-Inf, 1, Inf), labels = c("lo", "hi"))
  f <- nf(responded ~ cat, d, calib = ~ x2 + x3)
  m <- fm(f, ~ cat + inc)
  expect_equal(sum(m[c("catlo", "cathi"), "mean"]), 1)
  expect_equal(m["catlo", "se"], m["cathi", "se"], tolerance = 1e-8)
})

test_that("means do not depend on the origin and scale of the variables", {
  d <- calib_data()
  d$y2 <- 100 + 1000 * d$y
  d$z2 <- 5 - 1e4 * d$x2
  for (re in c("regression", "gmm")) {
    a <- fm(nf(responded ~ x1 + y, d, calib = ~ x1 + x2 + x3, reduce = re), ~y)
    b <- fm(nf(responded ~ x1 + y2, d, calib = ~ x1 + z2 + x3, reduce = re), ~y2)
    expect_equal(b$mean, 100 + 1000 * a$mean, tolerance = 1e-6)
    expect_equal(b$se, 1000 * a$se, tolerance = 1e-5)
  }
})

test_that("a fit without a solution gives NA and a warning", {
  set.seed(2)
  n <- 60
  x <- rnorm(n)
  y <- rnorm(n)
  r <- rep(c(TRUE, FALSE), n / 2)
  x[!r] <- x[!r] + 1.2
  d <- data.frame(y = ifelse(r, y, NA), x, r)
  expect_warning(a <- nf(r ~ y, d, calib = ~x), "not solved")
  expect_false(a$converged)
  expect_true(all(is.na(coef(a))) && is.na(fm(a, ~y)$mean))
})

# Skewed outcome, 11 totals, n = 300: often several solutions
skewed_data <- function(seed) {
  set.seed(seed)
  Z <- matrix(rnorm(3000), 300)
  colnames(Z) <- paste0("z", 1:10)
  y <- 2 + drop(Z %*% rep(sqrt(.33 / .67 / 10), 10)) + rexp(300) - 1
  r <- runif(300) < plogis(.6 - .6 * (y - 2) + .3 * Z[, 1])
  data.frame(y = ifelse(r, y, NA), r, Z)
}

test_that("of several solutions the one from response at random is used", {
  # The other solution has a strong effect of y and is closer to the totals, because
  # few units with huge weights make their variance large. In simulations it was the
  # worse one in each of 111 samples.
  set.seed(111)
  n <- 500
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + .5 * x1 + .8 * x2 + rexp(n) - 1
  r <- runif(n) < plogis(.9 + .3 * x1 - .5 * y)
  d <- data.frame(r, x1, x2, x3 = rnorm(n) + .4 * y, y = ifelse(r, y, NA))
  for (m in c("gmm", "regression")) {
    expect_warning(a <- nf(r ~ x1 + y, d, calib = ~ x1 + x2 + x3, reduce = m),
                   "2 solutions.*response at random")
    expect_equal(nrow(a$roots), 2)
    expect_lt(abs(NMAR:::fit_mean(a, ~y)$mean - mean(y)), .15)   # was 0.6 off
  }
})

test_that("several solutions are reported, each one solves the equations", {
  cal <- reformulate(paste0("z", 1:10))
  found <- 0
  for (s in 1:12) {
    d <- skewed_data(s)
    w <- NULL
    a <- withCallingHandlers(nf(r ~ z1 + y, d, calib = cal, reduce = "regression"),
      warning = function(e) {
        w <<- conditionMessage(e)
        invokeRestart("muffleWarning")
      })
    if (is.null(a$roots)) next
    found <- found + 1
    expect_match(w, "solutions; see `roots`")
    for (i in seq_len(nrow(a$roots))) {
      h <- NMAR:::.h_cal(a$roots[i, ], a$d)
      expect_lt(max(abs(a$d$M %*% h)) / 300, 1e-6)
    }
    expect_equal(unname(a$roots[1, ]), unname(coef(a)))
  }
  expect_gt(found, 0)
})

test_that("the test of extra totals equals Hansen's J of the core", {
  d <- calib_data()
  a <- nf(responded ~ x1 + y, d, calib = ~ x1 + x2 + x3, weights = "w", reduce = "gmm")
  p <- suppressMessages(NMAR:::ps_nmar(y ~ x1 + x2 + x3, ~x1, d, pop_totals = "sample",
    weights = "w", method = "chang_kott", imputation = "mean"))
  j <- NMAR:::.calib_test(a)
  expect_equal(j$df, 1L)
  expect_equal(j$J, NMAR:::.j_test(p)$J, tolerance = 1e-6)
  b <- nf(responded ~ x1 + y, d, calib = ~ x1 + x2)
  expect_match(NMAR:::.calib_test(b)$note, "nothing to test")
})
