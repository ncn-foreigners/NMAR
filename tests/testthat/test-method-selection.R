nf <- function(...) NMAR:::nmar_fit(..., method = "selection")
fm <- function(...) NMAR:::fit_mean(...)

# Normal outcome in the full sample; x2 is the instrument.
sel_data <- function(n = 1200, seed = 3, gy = -.6, F = plogis, a = 1.2) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + .5 * x1 + .8 * x2 + rnorm(n)
  r <- runif(n) < F(a + .3 * x1 + gy * y)
  data.frame(y = ifelse(r, y, NA), x1, x2, z = x2 + y + rnorm(n), r = as.numeric(r),
             w = 2 + 4 * pnorm(x1 + rnorm(n)), h = rep(1:4, length.out = n))
}
core <- function(...) suppressMessages(NMAR:::ps_nmar(..., model = "sample",
  method = "calibration", imputation = "mean"))

test_that("calibration equals the core: coefficients, variances and means", {
  d <- sel_data()
  tot <- c("(Intercept)" = 4800, x1 = 60, x2 = -50)
  for (T0 in list(tot, "sample")) for (v in c("finite", "superpopulation")) {
    a <- nf(r ~ y + x1, d, calib = ~ x2 + x1, outcome = y ~ x1 + x2, totals = T0,
            weights = "w", variance = v)
    p <- core(y ~ x1 + x2, ~x1, d, pop_totals = T0, weights = "w",
              sampling = if (v == "finite") "fixed" else "wr")
    i <- c("resp:(Intercept)", "resp:y", "resp:x1")
    expect_equal(unname(coef(a)), unname(coef(p)[i]), tolerance = 1e-8)
    expect_equal(unname(a$vcov), unname(p$vcov[i, i]), tolerance = 1e-7)
    expect_equal(unname(a$outcome$coefficients), unname(coef(p)[1:4]),
                 tolerance = 1e-8)
    expect_equal(unlist(fm(a, ~y)), c(mean = p$estimates[["Y2"]],
                                      se = p$se[["Y2_sandwich"]]), tolerance = 1e-8)
    expect_match(a$y_mean, "Y2")
    # any other variable: weights w / p; the outcome itself gives Y1 of the core
    b <- nf(r ~ y + x1, d, calib = ~ x2 + x1, outcome = y ~ x1 + x2, totals = T0,
            weights = "w", variance = v, imputation = FALSE)
    m <- fm(b, ~ y + z)
    expect_equal(m["y", "mean"], p$estimates[["Y1"]], tolerance = 1e-8)
    # with totals of the sample the core does not centre y, which changes the
    # variance estimate slightly (and more if the mean is far from zero)
    expect_equal(m["y", "se"], p$se[["Y1_sandwich"]],
                 tolerance = if (is.numeric(T0)) 1e-7 else 0.01)
    expect_equal(m["z", "mean"], sum(b$weights * d$z[d$r == 1]) / sum(b$weights))
    expect_equal(fm(a, ~z), m["z", ])
  }
})

test_that("calibration does not need the nonrespondents' covariates", {
  d <- sel_data()
  tot <- colSums(cbind("(Intercept)" = 1, d[c("x1", "x2")]))
  a <- nf(r ~ x1 + y, d, calib = ~ x1 + x2, outcome = y ~ x1 + x2, totals = tot)
  d0 <- d
  d0[d$r == 0, c("x1", "x2")] <- NA
  b <- nf(r ~ x1 + y, d0, calib = ~ x1 + x2, outcome = y ~ x1 + x2, totals = tot)
  expect_equal(coef(a), coef(b), tolerance = 1e-8)
  p <- core(y ~ x1 + x2, ~x1, d0, pop_totals = tot)
  expect_equal(unlist(fm(b, ~y)), c(mean = p$estimates[["Y3"]],
                                    se = p$se[["Y3_sandwich"]]), tolerance = 1e-8)
  expect_match(b$y_mean, "Y3")
})

test_that("calibration with a design or another family equals the core", {
  d <- sel_data()
  set.seed(1)
  b <- rbinom(nrow(d), 1, plogis(.5 * d$x1 + d$x2))
  d$r <- as.numeric(runif(nrow(d)) < pnorm(.8 + .3 * d$x1 - .7 * b))
  d$b <- ifelse(d$r == 1, b, NA)
  a <- nf(r ~ x1 + b, d, calib = ~ x1 + x2, outcome = b ~ x1 + x2, link = "probit",
          family = binomial(), weights = "w")
  p <- core(b ~ x1 + x2, ~x1, d, pop_totals = "sample", weights = "w",
            family = binomial(), link = "probit", sampling = "fixed")
  expect_true(a$converged && p$converged)
  expect_equal(unname(coef(a)), unname(p$coefficients$response),
               tolerance = 1e-8)
  expect_equal(unlist(fm(a, ~b), use.names = FALSE),
               c(p$estimates[["Y2"]], p$se[["Y2_sandwich"]]), tolerance = 1e-7)
  skip_if_not_installed("survey")
  d <- sel_data()
  des <- survey::svydesign(ids = ~1, strata = ~h, weights = ~w, data = d)
  a <- nf(r ~ x1 + y, des, calib = ~ x1 + x2, outcome = y ~ x1 + x2,
          informative = TRUE)
  p <- core(y ~ x1 + x2, ~x1, des, pop_totals = "sample", informative = TRUE)
  expect_true(a$converged && p$converged)
  expect_equal(unlist(fm(a, ~y), use.names = FALSE),
               c(p$estimates[["Y2"]], p$se[["Y2_sandwich"]]), tolerance = 1e-7)
})

test_that("calibration names the totals that are missing", {
  d <- sel_data(400)
  expect_error(nf(r ~ x1 + y, d, calib = ~x2, outcome = y ~ x1 + x2),
               "not identified")
  tot <- c("(Intercept)" = 400, x1 = 0, x2 = 0, z = 400)
  expect_error(nf(r ~ x1 + y, d, calib = ~ x2 + z, outcome = y ~ x1 + x2,
                  totals = tot), "missing: x1")
  expect_error(nf(r ~ x1 + y, d, calib = ~ x1 + z, outcome = y ~ x1 + x2,
                  totals = tot), "not in the response model \\(x2\\)")
  expect_error(nf(r ~ x1 + y, d, outcome = y ~ x1 + x2), "calib")
  expect_error(nf(r ~ x1 + y, d, calib = ~ x1 + x2), "needs `outcome`")
})

test_that("means do not depend on the origin and scale of the outcome", {
  d <- sel_data()
  d$y2 <- 1000 + 50 * d$y
  for (im in c(TRUE, FALSE)) {
    a <- fm(nf(r ~ x1 + y, d, calib = ~ x1 + x2, outcome = y ~ x1 + x2,
               weights = "w", imputation = im), ~y)
    b <- fm(nf(r ~ x1 + y2, d, calib = ~ x1 + x2, outcome = y2 ~ x1 + x2,
               weights = "w", imputation = im), ~y2)
    expect_equal(b$mean, 1000 + 50 * a$mean, tolerance = 1e-8)
    expect_equal(b$se, 50 * a$se, tolerance = 1e-6)
  }
})

test_that("calibration without a solution gives NA and a warning", {
  set.seed(2)
  n <- 60
  x <- rnorm(n)
  y <- rnorm(n)
  r <- rep(c(TRUE, FALSE), n / 2)
  x[!r] <- x[!r] + 1.2
  d <- data.frame(y = ifelse(r, y, NA), x, r)
  expect_warning(a <- nf(r ~ y, d, calib = ~x, outcome = y ~ x), "not solved")
  expect_false(a$converged)
  expect_true(all(is.na(coef(a))) && is.na(fm(a, ~y)$mean))
})
