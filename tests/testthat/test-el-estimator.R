# Reference values: el_engine() of version 0.3.0, which solved the equations of Qin,
# Leung and Shao (2002) with nleqslv (tolerance 1e-13).
el_ref_data <- function(link = plogis) {
  set.seed(11)
  n <- 500
  X <- matrix(rnorm(4 * n), n, dimnames = list(NULL, paste0("x", 1:4)))
  y <- drop(1 + X %*% c(0.5, 0.8, 0.4, 0)) + rnorm(n)
  y[runif(n) > link(0.9 + 0.3 * X[, 1] - 0.5 * y)] <- NA
  data.frame(X, y, st = rep(1:4, length.out = n), w = rep(c(1, 2, 3, 5), length.out = n))
}
f4 <- y ~ x1 + x2 + x3 + x4 | x1
mu0 <- c(x1 = 0, x2 = 0, x3 = 0, x4 = 0)
none <- function(...) el_engine(variance_method = "none", ...)
values <- function(fit) unname(c(fit$y_hat, coef(fit)))

test_that("estimates are those of Qin, Leung and Shao for more totals than parameters", {
  d <- el_ref_data()
  ref <- c(1.0040259, 0.8598288, -0.4852355, 0.2730588)
  expect_equal(values(nmar(f4, d, none())),
               c(1.0330501, 0.9262614, -0.5289897, 0.3018585), tolerance = 1e-6)
  expect_equal(values(nmar(f4, d, none(auxiliary_means = mu0))), ref, tolerance = 1e-6)
  expect_equal(values(nmar(f4, d[!is.na(d$y), ], none(auxiliary_means = mu0, n_total = 500))),
               ref, tolerance = 1e-6)
  expect_equal(values(nmar(f4, el_ref_data(pnorm), none(family = "probit"))),
               c(1.0360121, 1.0052210, -0.6150494, 0.3105583), tolerance = 1e-6)
})

test_that("a design with as many totals as parameters gives the known values", {
  skip_if_not_installed("survey")
  des <- survey::svydesign(ids = ~1, strata = ~st, weights = ~w, data = el_ref_data())
  a <- nmar(y ~ x1 + x2 | x1, des, el_engine(strata_augmentation = FALSE))
  expect_equal(values(a), c(1.0683710, 0.8228000, -0.4177067, 0.3193056), tolerance = 1e-6)
  b <- nmar(y ~ x1 + x2 | x1, des, calib_engine())
  expect_equal(a$y_hat, b$y_hat, tolerance = 1e-8)
  expect_equal(a$se, b$se, tolerance = 1e-6)
})

test_that("the analytic standard error agrees with the bootstrap", {
  skip_on_cran() # slow
  d <- el_ref_data()
  a <- nmar(f4, d, el_engine())
  expect_equal(a$inference$variance_method, "linearization")
  expect_equal(dim(vcov(a)), c(1L, 1L))
  set.seed(1)
  b <- nmar(f4, d, el_engine(variance_method = "bootstrap", bootstrap_reps = 200))
  expect_equal(a$y_hat, b$y_hat)
  expect_equal(a$se / b$se, 1, tolerance = 0.2)
})

test_that("respondents-only data show the number of sampled units", {
  d <- el_ref_data()
  r <- sum(!is.na(d$y))
  a <- nmar(f4, d[!is.na(d$y), ], el_engine(auxiliary_means = mu0, n_total = 500))
  expect_output(print(a), sprintf("Respondents: %d of 500", r))
  expect_equal(a$se, nmar(f4, d, el_engine(auxiliary_means = mu0))$se, tolerance = 1e-4)
  expect_false(any(grepl("jacobian|denominator", names(generics::glance(a)))))
})

test_that("covariates only in the response model are needed for respondents only", {
  d <- el_ref_data()
  a <- nmar(y ~ x2 + x3 + x4 | x1, d, el_engine())
  d$x1[is.na(d$y)] <- NA
  b <- nmar(y ~ x2 + x3 + x4 | x1, d, el_engine())
  expect_true(a$converged)
  expect_equal(b[c("y_hat", "se")], a[c("y_hat", "se")])
})

test_that("trimmed weights have no analytic standard error", {
  d <- el_ref_data()
  a <- nmar(f4, d, none())
  cap <- 0.8 * max(weights(a, scale = "population")) * sum(!is.na(d$y)) / 500
  expect_warning(b <- nmar(f4, d, el_engine(trim_cap = cap)), "bootstrap")
  expect_true(b$converged)
  expect_true(is.na(b$se))
  expect_gt(b$diagnostics$trimmed_fraction, 0)
  expect_equal(sum(weights(b, scale = "population")), 500)
})

test_that("units with weight zero do not matter", {
  skip_if_not_installed("survey")
  d <- el_ref_data()
  des <- survey::svydesign(ids = ~1, weights = ~w, data = d)
  des0 <- des
  des0$prob[1:50] <- Inf
  e <- none(strata_augmentation = FALSE)
  expect_equal(nmar(f4, des0, e)$y_hat, nmar(f4, des[51:500, ], e)$y_hat, tolerance = 1e-8)
})

test_that("control has maxit and tol; parameters of the old solver are ignored", {
  expect_warning(e <- none(control = list(global = "none", xtol = 1e-9, maxit = 50)), "global, xtol")
  expect_no_warning(none(control = list(maxit = 50, tol = 1e-9)))
  d <- el_ref_data()
  expect_equal(nmar(f4, d, e)$y_hat, nmar(f4, d, none())$y_hat, tolerance = 1e-8)
})

test_that("print and summary show the estimate, or why there is none", {
  d <- el_ref_data()
  a <- nmar(f4, d, el_engine())
  out <- capture.output(print(a), print(summary(a)))
  expect_true(any(grepl("empirical likelihood", out, ignore.case = TRUE)))
  expect_true(any(grepl("Instruments: x2, x3, x4", out)))
  expect_true(any(grepl("Pr\\(>\\|z\\|\\)", out)))
  b <- suppressWarnings(nmar(y ~ x1 | x1, d, el_engine()))
  expect_true(is.na(b$y_hat))
  expect_output(print(b), "NA, the response model is not identified")
})
