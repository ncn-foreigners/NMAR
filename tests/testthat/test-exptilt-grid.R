# Expectations of nonrespondents over a grid of outcomes instead of all outcomes of respondents
grid_data <- function(n, kind = "normal", seed = 1, sigma = 1, gy = 0.5) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  m <- 0.5 * x1 + 0.7 * x2
  y <- switch(kind, normal = m + sigma * rnorm(n), lognormal = exp(m + sigma * rnorm(n)),
              exponential = rexp(n) * exp(m), binomial = as.numeric(m + rnorm(n) > 0))
  r <- runif(n) < plogis(1 + 0.3 * x1 - gy * y)
  data.frame(y = ifelse(r, y, NA), x1, x2, w = runif(n, 1, 3))
}

test_that("grid weights keep moments up to order 3 and integrate smooth functions", {
  set.seed(1)
  y <- c(rexp(500), 25)
  w <- runif(501, 1, 3)
  s <- sd(y)
  t <- et_grid_points(y, function(y) y / s + log(y))
  expect_lt(length(t), 501)
  expect_identical(range(t), range(y))
  m <- drop(et_masses(y, w, t))
  for (k in 0:3) expect_equal(sum(m * t^k), sum(w * y^k), tolerance = 1e-10, info = k)
  expect_equal(sum(m * exp(-t)), sum(w * exp(-y)), tolerance = 1e-6)
  # few distinct outcomes: no grid
  expect_null(et_grid_points(c(0, 1, 1, 0), function(y) 100 * y))
  s <- et_support(c(2, 5, 2), c(1, 2, 3), function(y) y)
  expect_identical(s[c("y", "w", "w2", "grid")], list(y = c(2, 5), w = c(4, 2), w2 = c(10, 4), grid = FALSE))
})

test_that("the grid gives the estimates of the exact method", {
  skip_on_cran()
  fit <- function(d, k, link, exact) {
    suppressWarnings(nmar(y ~ x2 | x1, d, engine = exptilt_engine(
      y_dens = k, family = link, variance_method = "none", exact = exact, stopping_threshold = 1e-9)))
  }
  for (k in c("normal", "lognormal", "exponential")) for (link in c("logit", "probit")) {
    d <- grid_data(2600, k, seed = 2, gy = if (k == "normal") 0.5 else 0.2)
    a <- fit(d, k, link, TRUE)
    b <- fit(d, k, link, FALSE)
    expect_null(a$diagnostics$grid_points)
    expect_lt(b$diagnostics$grid_points, 500)
    expect_equal(b$y_hat, a$y_hat, tolerance = 1e-5, info = paste(k, link))
    expect_equal(coef(b), coef(a), tolerance = 1e-4, info = paste(k, link))
  }
  # covariates that explain little: the equations are flat, errors of the grid count more
  d <- grid_data(2600, sigma = 3, gy = 0.3)
  expect_equal(fit(d, "normal", "logit", FALSE)$y_hat, fit(d, "normal", "logit", TRUE)$y_hat, tolerance = 1e-3)
})

test_that("the grid with design weights", {
  skip_if_not_installed("survey")
  des <- survey::svydesign(ids = ~1, weights = ~w, data = grid_data(2600))
  f <- lapply(c(TRUE, FALSE), function(e) {
    nmar(y ~ x2 | x1, des, engine = exptilt_engine(variance_method = "none", exact = e, stopping_threshold = 1e-9))
  })
  expect_equal(f[[2]]$y_hat, f[[1]]$y_hat, tolerance = 1e-5)
})

test_that("a nonrespondent far from the outcomes of respondents", {
  fit <- function(d, ...) suppressWarnings(nmar(y ~ x2 | x1, d, engine = exptilt_engine(
    variance_method = "none", stopping_threshold = 1e-9, ...)))
  # outside their range: the largest outcome is a point of the grid
  d <- grid_data(2600)
  d[1, c("y", "x1", "x2")] <- list(NA, 0, 45)
  b <- fit(d)
  expect_lt(b$diagnostics$grid_points, 200)
  expect_equal(b$y_hat, fit(d, exact = TRUE)$y_hat, tolerance = 1e-4)
  # in a gap of 66 residual standard deviations: the grid is too coarse, all outcomes are used
  d[1:3, c("y", "x1", "x2")] <- list(c(NA, 70.03, 75), 0, c(55, 100, 107))
  b <- fit(d)
  expect_null(b$diagnostics$grid_points)
  expect_equal(b$y_hat, fit(d, exact = TRUE)$y_hat, tolerance = 1e-10)
  # the check of the grid
  m <- list(support = list(y = c(0, 1, 2, 3), grid = TRUE), kernel = rbind(c(-1, 9, 9, -1) / 16),
            data_0 = data.frame(y = NA), cols_delta = character(), family = logit_family())
  expect_true(et_grid_ok(m, c(0, 0)))
  m$kernel <- m$kernel * exp(1.8 * (0:3))
  expect_false(et_grid_ok(m, c(0, 0)))
  m$kernel <- rbind(c(-1, 0, 0, 0))
  expect_false(et_grid_ok(m, c(0, 0)))
  m$support$grid <- FALSE
  expect_true(et_grid_ok(m, c(0, 0)))
})

test_that("small samples are computed exactly, bootstrap samples on the grid", {
  d <- grid_data(800)
  e <- function(exact) exptilt_engine(bootstrap_reps = 5, exact = exact)
  fit <- function(exact) { set.seed(3); nmar(y ~ x2 | x1, d, engine = e(exact)) }
  a <- fit(TRUE)
  b <- fit(FALSE)
  expect_null(b$diagnostics$grid_points)
  expect_identical(b$y_hat, a$y_hat)
  expect_equal(se(b), se(a), tolerance = 1e-4)
})

test_that("a binary outcome needs two points", {
  d <- grid_data(3000, "binomial")
  a <- nmar(y ~ x2 | x1, d, engine = exptilt_engine(y_dens = "binomial", variance_method = "none", exact = TRUE))
  b <- nmar(y ~ x2 | x1, d, engine = exptilt_engine(y_dens = "binomial", variance_method = "none"))
  expect_equal(b$y_hat, a$y_hat, tolerance = 1e-10)
})

test_that("defaults: 50 bootstrap samples and no subsample below 100000 rows", {
  e <- exptilt_engine()
  expect_equal(c(e$bootstrap_reps, e$sample_size), c(50, 1e5))
  expect_false(e$exact)
  expect_error(exptilt_engine(exact = NA), "exact")
  d <- grid_data(12000)
  expect_no_message(f <- nmar(y ~ x2 | x1, d, engine = exptilt_engine(variance_method = "none")))
  expect_identical(f$sample$n_respondents, sum(!is.na(d$y)))
  expect_output(print(f), "Grid points: ")
  # no matrices with a row for each nonrespondent in the result
  expect_false(any(c("kernel", "f_matrix_nieobs") %in% names(f$extra$raw$model)))
})
