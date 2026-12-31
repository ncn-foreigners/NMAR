# nmar(weights = ) is short for a design with independent units.

w42 <- function(n = 400) {
  set.seed(21)
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), w = round(runif(n, 1, 4), 2))
  d$full <- 1 + d$x1 + d$x2 + rnorm(n)
  d$y <- ifelse(runif(n) < plogis(1.5 - 0.5 * d$full + 0.3 * d$x2), d$full, NA)
  d
}

test_that("weights give the results of a design with independent units", {
  skip_if_not_installed("survey")
  d <- w42()
  des <- survey::svydesign(ids = ~1, weights = ~w, data = d)
  engines <- list(method_calib(), method_el(), method_tilt(), method_selection(),
                  method_exptilt(variance_method = "none"), method_induced_logit())
  for (e in engines) {
    a <- nmar(y ~ x1 + x2 | x2, d, e, weights = w)
    b <- nmar(y ~ x1 + x2 | x2, des, e)
    expect_equal(a$y_hat, b$y_hat, tolerance = 1e-10)
    expect_equal(a$se, b$se, tolerance = 1e-10)
    expect_equal(as.numeric(weights(a)), as.numeric(weights(b)), tolerance = 1e-10)
    expect_false(isTRUE(all.equal(a$y_hat, nmar(y ~ x1 + x2 | x2, d, e)$y_hat)))
  }
  d$g <- cut(d$y, c(-Inf, 0.5, 2, Inf))
  e <- method_categorical()
  expect_equal(nmar(g ~ x1 | x2, d, e, weights = w)$y_hat,
               nmar(g ~ x1 | x2, survey::svydesign(ids = ~1, weights = ~w, data = d), e)$y_hat)
})

test_that("weights can be a column, a formula or a vector", {
  skip_if_not_installed("survey")
  d <- w42()
  f <- function(...) nmar(y ~ x1 + x2 | x2, d, method_calib(), ...)$y_hat
  ref <- f(weights = w)
  v <- d$w
  expect_equal(f(weights = ~w), ref)
  expect_equal(f(weights = v), ref)
  expect_equal(f(weights = d$w), ref)
  expect_equal(f(weights = 10 * w), ref)
  expect_equal(f(weights = NULL), f())
  expect_equal(do.call(nmar, list(y ~ x1 + x2 | x2, d, method_calib(), weights = v))$y_hat, ref)
  # inside a function the weights are found where nmar() is called
  g <- function(d, my) nmar(y ~ x1 + x2 | x2, d, method_calib(), weights = my)$y_hat
  expect_equal(g(d, v), ref)
})

test_that("weights that cannot be used are refused", {
  skip_if_not_installed("survey")
  d <- w42()
  f <- function(...) nmar(y ~ x1 + x2 | x2, d, method_calib(), ...)
  expect_error(f(weights = 1:3), "one number for each of the 400 rows")
  expect_error(f(weights = "w"), "must be numeric")
  expect_error(f(weights = replace(w, 2, NA)), "missing or infinite")
  expect_error(f(weights = replace(w, 2, Inf)), "missing or infinite")
  expect_error(f(weights = replace(w, 2, -1)), "negative")
  expect_error(f(weights = 0 * w), "all zero")
  expect_error(f(weights = ~w + x1), "one variable")
  expect_error(f(weights = nothere), "nothere")
  des <- survey::svydesign(ids = ~1, weights = ~w, data = d)
  expect_error(nmar(y ~ x1 | x2, des, method_calib(), weights = w), "already in the design")
  val <- transform(d[1:100, ], y = full)
  expect_error(nmar(y ~ x1 + x2, d, method_mbc(~ y + x1, val), weights = w),
               "method_mbc\\(\\) does not support")
})

test_that("weights work with a table of counts", {
  skip_if_not_installed("survey")
  v <- NMAR::voting
  v$w <- seq(1, 2, length.out = nrow(v))
  e <- method_exptilt_nonparam(refusal_col = "Refusal", max_iter = 5000)
  f <- Voted_A + Voted_B + Other ~ Gender | Age_group
  des <- survey::svydesign(ids = ~1, weights = ~w, data = v)
  a <- suppressWarnings(nmar(f, v, e, weights = w))
  b <- suppressWarnings(nmar(f, des, e))
  expect_equal(a$data_final, b$data_final)
})

test_that("the printed call shows the weights", {
  skip_if_not_installed("survey")
  d <- w42()
  line <- function(...) NMAR:::nmar_format_call_line(nmar(y ~ x1 | x2, d, method_calib(), ...))
  expect_match(line(weights = w), "data = <data.frame: N=[0-9.]+>, method = [^,]+, weights = w\\)$")
  expect_match(line(weights = ~w), "weights = ~w\\)$")
  expect_no_match(line(weights = NULL), "weights")
  k <- do.call(nmar, list(y ~ x1 | x2, d, method_calib(), weights = d$w))
  expect_match(NMAR:::nmar_format_call_line(k), "weights = <400 numbers>\\)$")
})
