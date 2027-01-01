quiet <- function(x) suppressWarnings(suppressMessages(x))

test_that("the AR curve agrees with the point estimates and the J test", {
  s <- sim_ps(1700, seed = 3)
  f <- ps_nmar(f_out, f_resp, s$data, s$totals, target = exp, imputation = "mean",
               method = "chang_kott")
  a <- nmar_weak_ci(f)
  expect_equal(a$min_AR, ns(".j_test")(f)$J, tolerance = 1e-3)
  expect_equal(a$df, 2L)
  st <- ns(".ar_setup")(f)
  # one excluded total: exactly identified, AR = 0 at the estimate
  g <- ps_nmar(ly ~ gender + age + hhsize + distB, f_resp, s$data, s$totals,
               target = exp, imputation = "mean")
  sg <- ns(".ar_setup")(g)
  p <- sg$at(g$xi[["resp:ly"]], unname(g$xi[7:10]))
  expect_lt(p$AR, 1e-10)
  expect_equal(p$mean, g$estimates[["Y1"]], tolerance = 1e-8)
  expect_equal(unname(p$gv), unname(g$xi[7:10]), tolerance = 1e-6)
  b <- nmar_weak_ci(g, type = "subset")
  # strong instrument: close to the Wald intervals
  expect_equal(unname(b$gamma_y[1, ]), unname(b$wald[1, ]), tolerance = 0.1)
  expect_equal(unname(b$mean[1, ]), unname(b$wald[2, ]), tolerance = 0.02)
  # end points solve AR = critical value
  e <- b$gamma_y[1, 1]
  expect_equal(sg$at(e, p$gv + (e - p$gy) * p$dgv)$AR, qchisq(0.95, 1), tolerance = 1e-4)
  # projection contains subset
  pr <- nmar_weak_ci(g)
  expect_true(pr$mean[1, 1] < b$mean[1, 1] && pr$mean[1, 2] > b$mean[1, 2])
  expect_equal(pr$gamma_y, b$gamma_y)
})

test_that("the statistic equals the minimised GMM objective in linearised form", {
  s <- sim_ps(900)
  f <- ps_nmar(f_out, f_resp, s$data, s$totals, imputation = "mean", method = "chang_kott",
               sampling = "fixed")
  st <- ns(".ar_setup")(f)
  gy <- -0.3
  p <- st$at(gy, st$start)
  d <- f$d
  eta <- drop(d$V %*% p$gv) + gy * d$y
  a <- 1 + exp(-eta)
  C <- d$Cmat
  h <- colSums(C * a) - d$Ctot
  V <- crossprod(C * (a * (a - 1)), C)
  D <- crossprod(C * (a - 1), d$V)
  Vi <- solve(V)
  b <- solve(t(D) %*% Vi %*% D, t(D) %*% Vi %*% h)
  r <- h - D %*% b
  expect_equal(p$AR, drop(t(r) %*% Vi %*% r), tolerance = 1e-6)
  # derivative of gamma_v along the curve
  q <- st$at(gy + 1e-4, p$gv)
  expect_equal(unname((q$gv - p$gv) / 1e-4), unname(p$dgv), tolerance = 1e-3)
})

test_that("the statistic does not depend on the coding of the covariates", {
  s <- sim_ps(900)
  dat <- s$data
  dat$z <- dat$age + 3 * dat$hhsize - 2 * dat$earners
  tot <- c(s$totals, z = s$totals[["age"]] + 3 * s$totals[["hhsize"]] -
             2 * s$totals[["earners"]])
  a <- nmar_weak_ci(ps_nmar(f_out, f_resp, s$data, s$totals, imputation = "mean"))
  b <- nmar_weak_ci(ps_nmar(ly ~ gender + z + earners + hhsize + distB, f_resp, dat, tot,
                     imputation = "mean"))
  expect_equal(a$gamma_y, b$gamma_y, tolerance = 1e-5)
  expect_equal(a$mean, b$mean, tolerance = 1e-5)
})

test_that("the statistic has the right mean when the instruments are irrelevant", {
  skip_on_cran() # slow
  ar <- vapply(1:80, function(k) {
    set.seed(1000 + k)
    n <- 800
    d <- data.frame(v = rnorm(n), z1 = rnorm(n), z2 = runif(n))
    d$y <- 1 + 0.4 * d$v + rnorm(n, 0, 0.7)
    tot <- c("(Intercept)" = n, colSums(d[c("v", "z1", "z2")]))
    d$y[runif(n) > plogis(0.5 + 0.2 * d$v - 0.5 * d$y)] <- NA
    f <- quiet(ps_nmar(y ~ v + z1 + z2, ~ v, d, tot, imputation = "mean",
                       sampling = "fixed"))
    st <- ns(".ar_setup")(f)
    st$at(-0.5, st$start)$AR
  }, 0)
  expect_lt(abs(mean(ar) - 2), 0.8)
})

test_that("sets are unbounded when nothing is learned, also without a fit", {
  set.seed(5)
  n <- 700
  d <- data.frame(v = rnorm(n), z = rnorm(n))
  d$y <- 1 + 0.4 * d$v + rnorm(n, 0, 0.7)
  tot <- c("(Intercept)" = n, colSums(d))[1:3]
  d$y[runif(n) > plogis(0.5 - 0.5 * d$y)] <- NA
  f <- quiet(ps_nmar(y ~ v + z, ~ v, d, tot, imputation = "mean"))
  a <- nmar_weak_ci(f)
  expect_true(any(is.infinite(a$gamma_y)))
  expect_true(any(is.infinite(a$mean)))
  expect_output(print(a), "Infinite end point")
  f$converged <- FALSE
  b <- nmar_weak_ci(f)
  expect_equal(b$gamma_y, a$gamma_y)
  expect_true(all(is.na(b$wald)))
  expect_output(print(b), "not available")
})

test_that("gamma_y can be restricted to a known range", {
  s <- sim_ps(1700, seed = 3)
  f <- ps_nmar(ly ~ gender + age + hhsize + distB, f_resp, s$data, s$totals,
               imputation = "mean")
  a <- nmar_weak_ci(f)
  b <- nmar_weak_ci(f, range = c(-3, 3))                  # contains the whole set
  expect_equal(b$gamma_y, a$gamma_y, tolerance = 1e-6)
  expect_equal(b$mean, a$mean, tolerance = 1e-6)
  k <- nmar_weak_ci(f, range = c(-0.5, -0.1))             # cuts it on both sides
  expect_equal(unname(k$gamma_y[1, ]), c(-0.5, -0.1))
  expect_true(k$mean[1, 1] > a$mean[1, 1] && k$mean[1, 2] < a$mean[1, 2])
  expect_equal(nmar_weak_ci(f, range = c(-1e3, 1e3))$gamma_y, a$gamma_y, tolerance = 1e-6)
  expect_output(print(k), "restricted")
  expect_error(nmar_weak_ci(f, range = c(50, 60)), "Too few")
  expect_error(nmar_weak_ci(f, range = c(1, -1)), "larger upper")
})

test_that("designs, weights, direct effects and the mean-score route work", {
  skip_on_cran() # slow
  # respondents' route: sample totals (mip) equal known totals when w = 1
  r <- sim_resp("gaussian", 1500)
  m <- ps_nmar(y ~ v + z, ~ v, r$data, r$totals[1], model = "respondents",
               method = "mip", imputation = "mean", sampling = "fixed")
  k <- ps_nmar(y ~ v + z, ~ v, r$data, r$totals, model = "respondents", imputation = "mean",
               sampling = "fixed")
  a <- nmar_weak_ci(m)
  b <- nmar_weak_ci(k)
  expect_equal(a$gamma_y, b$gamma_y, tolerance = 1e-6)
  expect_equal(a$mean, b$mean, tolerance = 1e-6)
  # binary outcome: the mean stays in [0, 1]
  q <- sim_resp("binomial", 500)
  z <- nmar_weak_ci(ps_nmar(y ~ v + z, ~ v, q$data, q$totals, model = "respondents",
                     family = binomial, imputation = "mean"))
  expect_true(all(z$mean >= 0 & z$mean <= 1))
  # clusters and unequal weights
  set.seed(9)
  s <- sim_ps(6000)
  pop <- s$data
  pop$psu <- rep(1:300, each = 20)
  pop$h <- rep(1:5, each = 1200)
  pop$ly <- s$ly
  smp <- pop[pop$psu %in% unlist(lapply(0:4, function(h) h * 60 + sample(60, 15))), ]
  smp$w <- 4
  smp$ly[!s$R[as.integer(rownames(smp))]] <- NA
  f <- ps_nmar(f_out, f_resp, smp, s$totals, weights = "w", strata = "h",
               cluster = "psu", imputation = "mean")
  g <- ps_nmar(f_out, f_resp, smp, s$totals, weights = "w", imputation = "mean")
  x <- nmar_weak_ci(f)
  expect_equal(x$crit[["gamma_y"]], 70 * 2 / 69 * qf(0.95, 2, 69))
  expect_equal(x$gamma_y, nmar_weak_ci(g)$gamma_y, tolerance = 0.5)
  # mean-score route with a design and weights
  h <- quiet(ps_nmar(y ~ v + z, ~ v, cbind(r$data, w = 2, psu = rep(1:100, 15)),
                     c("(Intercept)" = 3000), weights = "w", cluster = "psu",
                     model = "respondents", method = "mip", imputation = "mean"))
  expect_true(all(is.finite(nmar_weak_ci(h)$gamma_y)))
  h1 <- quiet(ps_nmar(y ~ v + z, ~ v, cbind(r$data, w = 2), c("(Intercept)" = 3000),
                      weights = "w", model = "respondents", method = "mip",
                      imputation = "mean"))
  expect_equal(nmar_weak_ci(h)$mean, nmar_weak_ci(h1)$mean, tolerance = 0.1)
  # direct effects shift gamma_y
  s <- sim_ps(1700, seed = 3)
  f0 <- ps_nmar(ly ~ gender + age + hhsize + distB, f_resp, s$data, s$totals,
                imputation = "mean", delta = c(age = 0.01))
  a0 <- nmar_weak_ci(f0)
  i <- which.min(a0$curve$AR)
  expect_equal(a0$curve$gamma_y[i], f0$xi[["resp:ly"]], tolerance = 1e-3)
})

test_that("an estimate outside the set is reported", {
  # the instrument z affects response directly. The estimate uses mostly the outcome model
  # of the strong covariate x, the set only the total of z.
  set.seed(5)
  n <- 1000
  d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5))
  d$y <- rbinom(n, 1, plogis(-0.5 + 2.5 * d$x + 0.5 * d$z))
  d$y[runif(n) > plogis(0.5 + 0.3 * d$x - d$y + 0.8 * d$z)] <- NA
  f <- quiet(nmar(y ~ x + z | x, d, method = method_exptilt(family = binomial())))
  k <- quiet(nmar_weak_ci(f))
  g <- coef(f)[["y"]]
  expect_false(any(k$gamma_y[, 1] <= g & g <= k$gamma_y[, 2]))
  # by interpolation on the curve
  expect_equal(k$test_fit[["AR"]], approx(k$curve$gamma_y, k$curve$AR, g)$y, tolerance = 1e-3)
  expect_equal(k$test_fit[["p.value"]], pchisq(k$test_fit[["AR"]], 1, lower.tail = FALSE))
  expect_lt(k$test_fit[["p.value"]], 0.05)
  expect_output(print(k), "The estimate lies outside the set")

  # no solution: no test
  f <- quiet(nmar(y ~ x + z | x, d, method = "calib"))
  expect_true(is.na(quiet(nmar_weak_ci(f))$test_fit[["AR"]]))

  # one total and no outcome model in the estimate: it reproduces the total, AR = 0
  s <- sim_ps(1700, seed = 3)
  f <- ps_nmar(ly ~ gender + age + hhsize + distB, f_resp, s$data, s$totals,
               imputation = "mean")
  k <- nmar_weak_ci(f)
  expect_lt(k$test_fit[["AR"]], 1e-8)
  expect_false(any(grepl("outside the set", capture.output(print(k)))))
})

test_that("nmar_weak_ci checks its input, prints and plots", {
  s <- sim_ps(900)
  f <- ps_nmar(f_out, f_resp, s$data, s$totals, imputation = "mean")
  expect_error(nmar_weak_ci(1), "result of nmar")
  expect_error(nmar_weak_ci(f, min_ess = 1e4), "min_ess")
  a <- nmar_weak_ci(f, type = "subset")
  expect_output(print(a), "subset critical value")
  pdf(NULL)
  on.exit(dev.off())
  expect_s3_class(plot(a), "nmar_weak_ci")
  e <- f
  e$cal$tot[colnames(e$cal$C) == "earners"] <- e$cal$tot[colnames(e$cal$C) == "earners"] * 1.2
  b <- nmar_weak_ci(e)
  expect_null(b$gamma_y)
  expect_output(print(b), "Empty set")
  e <- f
  e$cal$C <- e$cal$C[, 1:2]
  e$cal$tot <- e$cal$tot[1:2]
  expect_error(nmar_weak_ci(e), "must be known")
})
