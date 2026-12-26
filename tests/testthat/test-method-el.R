nf <- function(...) NMAR:::nmar_fit(...)
# the likelihood of ps_nmar(), where only response is random
nr <- function(...) nf(..., method = "el", likelihood = "response")
fm <- function(...) NMAR:::fit_mean(...)

el_data <- function(n = 1200, seed = 4, link = plogis) {
  set.seed(seed)
  X <- matrix(rnorm(5 * n), n, dimnames = list(NULL, paste0("x", 1:5)))
  y <- drop(1 + X %*% c(.5, .8, .4, 0, 0)) + rnorm(n, 0, .8)
  r <- runif(n) < link(.9 + .3 * X[, 1] - .5 * y)
  data.frame(X, y = ifelse(r, y, NA), responded = as.numeric(r),
             w = runif(n, 1.5, 8), h = rep(1:4, length.out = n))
}
f3 <- responded ~ x1 + y
c5 <- ~ x1 + x2 + x3 + x4 + x5
tot5 <- function(d, w = d$w) colSums(w * model.matrix(c5, d))

# The core of psnmar with the same model; `d` is a data frame or a design.
core_el <- function(d, tot, ...) {
  suppressMessages(NMAR:::ps_nmar(y ~ x1 + x2 + x3 + x4 + x5, ~x1, d,
    pop_totals = tot, method = "el", imputation = "mean", ...))
}
expect_core <- function(a, p, se = TRUE) {
  i <- grep("^resp:", rownames(p$vcov))
  expect_equal(unname(coef(a)), unname(p$coefficients$response), tolerance = 1e-6)
  expect_equal(unname(a$vcov), unname(p$vcov[i, i]), tolerance = 1e-5)
  expect_equal(unname(a$weights), unname(weights(p)), tolerance = 1e-6)
  expect_equal(a$cal_factor, unname(p$cal_factor), tolerance = 1e-6)
  expect_equal(a$el_ratio[1:2], p$el_ratio[1:2], tolerance = 1e-6)
  m <- fm(a, ~y)
  expect_equal(m$mean, unname(p$estimates["Y1"]), tolerance = 1e-7)
  if (se) expect_equal(m$se, unname(p$se["Y1_sandwich"]), tolerance = 1e-5)
}

test_that("as many totals as parameters: the EL engine and calibration weighting", {
  d <- el_data()
  mu <- c(x1 = .02, x2 = -.01)
  tot <- 1200 * c("(Intercept)" = 1, mu)
  for (l in c("logit", "probit", "cloglog")) {
    a <- nf(f3, d, calib = ~ x1 + x2, totals = tot, method = "el", link = l)
    b <- nf(f3, d, calib = ~ x1 + x2, totals = tot, link = l)
    expect_equal(coef(a), coef(b), tolerance = 1e-9)
    expect_equal(a$vcov, b$vcov, tolerance = 1e-9)
    expect_equal(a$weights, b$weights, tolerance = 1e-9)
    expect_equal(fm(a, ~ y + x3), fm(b, ~ y + x3), tolerance = 1e-9)
    expect_equal(a$cal_factor, rep(1, sum(d$responded)))
    expect_identical(unname(a$el_ratio), c(0, 0, NA))
    if (l == "cloglog") next                     # not in the engine
    e <- nmar(y ~ x1 + x2 | x1, d, el_engine(variance_method = "none", family = l,
                                             auxiliary_means = mu))
    expect_equal(fm(a, ~y)$mean, unname(e$y_hat), tolerance = 1e-6)
    expect_equal(unname(coef(a)[c("(Intercept)", "x1", "y")]),
                 unname(coef(e)[c("(Intercept)", "x1", "y")]), tolerance = 1e-5)
  }
})

test_that("more totals than parameters: equal to the core of psnmar", {
  skip_on_cran() # slow
  d <- el_data()
  tot <- tot5(d) + c(40, 50, -60, 30, 20, 10)
  # known totals, all links
  for (l in c("logit", "probit", "cloglog")) {
    a <- nr(f3, d, calib = c5, totals = tot, weights = "w", link = l)
    expect_core(a, core_el(d, tot, weights = "w", link = l))
  }
  # totals of the sample
  a <- nr(f3, d, calib = c5)
  expect_core(a, core_el(d, "sample"))
  a <- nr(f3, d, calib = c5, weights = "w")
  expect_core(a, core_el(d, "sample", weights = "w"), se = FALSE)
  # external totals, N known
  ext <- list(tot[1], NMAR:::nmar_totals(tot[-1], rep(60^2, 5), "external"))
  a <- nr(f3, d, calib = c5, totals = ext, weights = "w")
  p <- core_el(d, ext, weights = "w")
  expect_core(a, p, se = FALSE)
  expect_gt(fm(a, ~y)$se, fm(nr(f3, d, calib = c5, totals = tot, weights = "w"), ~y)$se)
})

test_that("the likelihood is that of the whole sample", {
  # Qin, Leung and Shao (2002): sum_R log(k_i) + n0 log(1 - W) with W = sum_R k_i / N,
  # maximised here over the weights and the parameters by a general optimiser
  d <- el_data(300)
  tot <- c("(Intercept)" = 300, x1 = 0, x2 = 0, x3 = 0)
  a <- nf(f3, d, calib = ~ x1 + x2 + x3, totals = tot, method = "el")
  r <- d$responded == 1
  C <- cbind(1, as.matrix(d[r, c("x1", "x2", "x3")]))
  U <- cbind(1, d$x1, d$y)[r, ]
  n0 <- sum(!r)
  prof <- function(b) {
    ac <- rbind(C / plogis(drop(U %*% b)), matrix(0, n0, 4))
    g <- t(t(ac) - tot / 300)
    max <- optim(numeric(4), function(l) {
      x <- 1 + drop(g %*% l)
      if (any(x <= 0)) 1e10 else -sum(log(x))
    }, function(l) -colSums(g / (1 + drop(g %*% l))), method = "BFGS",
    control = list(reltol = 1e-15, maxit = 500))
    -max$value
  }
  expect_equal(2 * prof(coef(a)), a$el_ratio[["statistic"]], tolerance = 1e-6)
  h <- diag(3) * 0.02
  for (j in 1:3) for (s in c(-1, 1)) {
    expect_gt(prof(coef(a) + s * h[j, ]), prof(coef(a)))
  }
})

test_that("the weights reproduce every total and means are linear in the variable", {
  d <- el_data()
  R <- d$responded == 1
  tot <- tot5(d) + c(40, 50, -60, 30, 20, 10)
  for (T0 in list("sample", tot)) {
    a <- nf(f3, d, calib = c5, totals = T0, weights = "w", method = "el")
    TT <- if (is.character(T0)) tot5(d) else T0
    expect_true(all(a$weights > 0))
    expect_gt(diff(range(a$cal_factor)), .01)
    expect_equal(colSums(a$weights * model.matrix(c5, d)[R, ]), TT, tolerance = 1e-9)
    m <- fm(a, ~ y + x2 + I(y - 3 * x2))
    expect_equal(m$mean[1], sum(a$weights * d$y[R]) / TT[[1]], tolerance = 1e-9)
    expect_equal(m$mean[3], m$mean[1] - 3 * m$mean[2], tolerance = 1e-9)
    expect_equal(m$mean[2], TT[["x2"]] / TT[[1]], tolerance = 1e-9)
  }
  # the mean of a calibration variable is known
  expect_lt(m$se[2], 1e-6)
})

test_that("means do not depend on the origin and scale of the variables", {
  d <- el_data()
  d$y2 <- 1000 + 100 * d$y
  d$z2 <- 5 - 1e4 * d$x2
  tot <- tot5(d)
  V <- diag(c(50, 60, 60, 60, 60, 60)^2)
  A <- diag(6)                                   # z2 = 5 - 1e4 x2
  A[3, c(1, 3)] <- c(5, -1e4)
  nz <- sub("x2", "z2", names(tot))
  T1 <- list("sample", tot, NMAR:::nmar_totals(tot, V, "external"))
  T2 <- list("sample", stats::setNames(drop(A %*% tot), nz),
             NMAR:::nmar_totals(stats::setNames(drop(A %*% tot), nz), A %*% V %*% t(A),
                              "external"))
  for (i in 1:3) {
    a <- nf(f3, d, calib = c5, totals = T1[[i]], weights = "w", method = "el")
    b <- nf(responded ~ x1 + y2, d, calib = ~ x1 + z2 + x3 + x4 + x5,
            totals = T2[[i]], weights = "w", method = "el")
    expect_equal(coef(b)[["y2"]], coef(a)[["y"]] / 100, tolerance = 1e-6)
    expect_equal(a$el_ratio, b$el_ratio, tolerance = 1e-6)
    ma <- fm(a, ~y)
    mb <- fm(b, ~y2)
    expect_equal(mb$mean, 1000 + 100 * ma$mean, tolerance = 1e-7)
    expect_equal(mb$se, 100 * ma$se, tolerance = 1e-5)
  }
})

test_that("as many totals as parameters: solutions have the same likelihood", {
  # the EL engine reaches 1.705 (log-likelihood -1107.6) and 2.503 (-1111.5) from
  # different starts; the second does not solve the calibration equations
  set.seed(1)
  d <- data.frame(X = rnorm(300))
  d$Y <- 2 + 0.5 * d$X + rnorm(300)
  d$Y[runif(300) > plogis(-0.6 + 0.4 * d$Y)] <- NA
  expect_warning(a <- nf(~ Y, d, calib = ~X, totals = c("(Intercept)" = 300, X = 0),
                         method = "el"), "2 solutions")
  expect_equal(fm(a, ~Y)$mean, 1.705039, tolerance = 1e-6)
  D <- a$d
  D$el <- TRUE
  P <- apply(a$roots, 1, function(g) NMAR:::.el_profile(g, D, deriv = FALSE)$value)
  expect_equal(P, c(0, 0), tolerance = 1e-10)
  Y <- D$y
  mean_at <- function(g) sum(Y * NMAR:::.a_obs(g, D)) / 300
  expect_equal(apply(a$roots, 1, mean_at), c(1.70504, 3.1979), tolerance = 1e-5)
  expect_gt(NMAR:::.el_profile(c(1.9839, -.6342), D, deriv = FALSE)$value, 7)
})

test_that("root = \"best\" uses the best of several optima", {
  # by a grid search over the coefficient of y, P has minima 6.477 at -0.74 and
  # 6.099 at -2.89; response at random leads to the first
  set.seed(63)
  n <- 100
  X <- matrix(rnorm(5 * n), n, dimnames = list(NULL, paste0("x", 1:5)))
  y <- drop(1 + X %*% c(.5, .8, .4, 0, 0)) + (rexp(n) - 1) * .8
  r <- runif(n) < plogis(.4 + .3 * X[, 1] - .5 * y)
  d <- data.frame(X, y = ifelse(r, y, NA), r)
  expect_warning(a <- nr(r ~ x1 + y, d, calib = c5, root = "best"), "2 local maxima")
  expect_equal(unname(a$roots[, "el_ratio"]) / 2, c(6.099453, 6.476715),
               tolerance = 1e-6)
  expect_equal(unname(a$roots[, "y"]), c(-2.889669, -.7415874), tolerance = 1e-5)
  expect_equal(coef(a), a$roots[1, 1:3])
  expect_equal(a$el_ratio[["statistic"]], a$roots[1, 4], ignore_attr = TRUE)
  expect_equal(colSums(a$weights * cbind(1, X[r, ])), c(n, colSums(X)),
               ignore_attr = TRUE, tolerance = 1e-9)
  b <- nr(r ~ x1 + y, d, calib = c5,
          control = NMAR:::ps_control(multistart = FALSE))
  expect_equal(coef(b), a$roots[2, 1:3], tolerance = 1e-6)
})

test_that("the best solution can be spurious and is not the default", {
  # true mean 1; at the solution with the smaller ratio one unit has a fifth of
  # the weight
  set.seed(100025)
  n <- 2000
  X <- matrix(rnorm(n * 3), n, dimnames = list(NULL, paste0("x", 1:3)))
  y <- drop(1 + X %*% c(.5, .8, .4)) + .8 * (rexp(n) - 1)
  r <- runif(n) < plogis(.9 + .3 * X[, 1] - .5 * y)
  d <- data.frame(X, y = ifelse(r, y, NA), r)
  tot <- c("(Intercept)" = n, x1 = 0, x2 = 0, x3 = 0)
  el <- function(...) nr(r ~ x1 + y, d, calib = ~ x1 + x2 + x3, totals = tot, ...)
  expect_warning(a <- el(root = "best"), "highest one is used")
  expect_warning(b <- el(), "response at random is used")
  expect_equal(fm(a, ~y)$mean, 2.629, tolerance = 1e-3)
  expect_equal(fm(b, ~y)$mean, 1.022, tolerance = 1e-3)
  expect_equal(a$roots, b$roots[2:1, ])
  expect_equal(unname(a$roots[, "max_share"]), c(.215, .004), tolerance = .02)
  expect_equal(max(a$weights) / sum(a$weights), a$roots[[1, "max_share"]])
  expect_equal(coef(b), b$roots[1, 1:3])
  expect_equal(b$el_ratio[["statistic"]], b$roots[[1, "el_ratio"]])
})

test_that("standard errors under a design equal those of the core", {
  skip_if_not_installed("survey")
  d <- el_data()
  tot <- tot5(d) + c(40, 50, -60, 30, 20, 10)
  ds <- function(d) survey::svydesign(ids = ~1, strata = ~h, weights = ~w, data = d)
  a <- nr(f3, ds(d), calib = c5, totals = tot)
  p <- core_el(ds(d), tot)
  expect_core(a, p)
  expect_true(is.na(a$el_ratio[["p.value"]]))
  # totals of the sample: the core subtracts sum(a y) / N instead of the mean of y,
  # which makes no difference if this mean is zero
  b <- nr(f3, ds(d), calib = c5)
  expect_core(b, core_el(ds(d), "sample"), se = FALSE)
  m <- fm(b, ~y)
  d$y <- d$y - m$mean
  p <- core_el(ds(d), "sample")
  expect_equal(m$se, unname(p$se["Y1_sandwich"]), tolerance = 1e-3)
  # replicate weights
  set.seed(1)
  rd <- survey::as.svrepdesign(ds(el_data()), type = "bootstrap", replicates = 60)
  a <- nr(f3, rd, calib = c5, totals = tot)
  expect_core(a, core_el(rd, tot))
})

test_that("covariates of nonrespondents are not needed if totals are known", {
  d <- el_data()
  tot <- tot5(d)
  a <- nf(f3, d, calib = c5, totals = tot, weights = "w", method = "el")
  d[d$responded == 0, paste0("x", 1:5)] <- NA
  b <- nf(f3, d, calib = c5, totals = tot, weights = "w", method = "el")
  expect_equal(coef(a), coef(b))
  expect_equal(fm(a, ~y), fm(b, ~y))
})

test_that("the ratio test has a p-value only if its reference is valid", {
  skip_on_cran() # slow
  d <- el_data()
  tot <- tot5(d)
  el <- function(...) nr(f3, d, calib = c5, ...)
  p <- function(a) a$el_ratio[["p.value"]]
  a <- el(totals = tot, weights = "w")
  expect_equal(a$el_ratio[["df"]], 3)
  expect_equal(p(a), pchisq(a$el_ratio[["statistic"]], 3, lower.tail = FALSE))
  s <- el()                                      # totals of an iid sample
  expect_false(is.na(p(s)))
  expect_true(is.na(p(el(weights = "w"))))       # estimated, unequal weights
  expect_true(is.na(p(el(totals = tot5(d, 1)))))   # known, superpopulation
  expect_true(is.na(p(el(totals = NMAR:::nmar_totals(tot, rep(1, 6), "external"),
                         weights = "w"))))
  # close to the test based on the equations, which exists in all cases
  expect_equal(s$el_ratio[["statistic"]], NMAR:::.calib_test(s)$J, tolerance = .1)
  expect_false(is.na(NMAR:::.calib_test(el(weights = "w"))$p.value))
  # likelihood of an iid sample: known totals of the superpopulation
  el <- function(...) nf(f3, d, calib = c5, method = "el", ...)
  a <- el(totals = tot5(d, 1))
  expect_equal(p(a), pchisq(a$el_ratio[["statistic"]], 3, lower.tail = FALSE))
  expect_equal(a$el_ratio[["statistic"]], NMAR:::.calib_test(a)$J, tolerance = .1)
  expect_true(is.na(p(el())))
  expect_true(is.na(p(el(totals = tot, weights = "w"))))
})

test_that("a fit without a solution gives NA and a warning", {
  # just identified, as in the test of method "calib"
  set.seed(2)
  n <- 60
  x <- rnorm(n)
  y <- rnorm(n)
  r <- rep(c(TRUE, FALSE), n / 2)
  x[!r] <- x[!r] + 1.2
  d <- data.frame(y = ifelse(r, y, NA), x, r)
  expect_warning(a <- nf(r ~ y, d, calib = ~x, method = "el"), "not solved")
  expect_true(all(is.na(coef(a))) && is.na(fm(a, ~y)$mean) && is.na(fm(a, ~y)$se))
  # every total is inside the range of the respondents, but not the combination
  d <- data.frame(y = c(1:30, rep(NA, 30)) %% 7, a = rep(c(0, 0, 1), 20),
                  b = rep(c(0, 1, 0), 20))
  tot <- c("(Intercept)" = 60, a = 40, b = 40)
  expect_warning(e <- nf(~ y, d, calib = ~ a + b, method = "el", totals = tot),
                 "not solved")
  expect_false(e$converged)
  expect_true(all(is.na(coef(e))) && all(is.na(e$weights)) && is.na(fm(e, ~y)$mean))
})
