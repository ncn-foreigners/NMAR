test_that("weighted moments and masks of the scaling recipe", {
  st <- NMAR:::compute_weighted_stats
  x <- c(1, 2, 6)
  w <- c(1, 2, 1)
  m <- sum(w * x) / 4
  expect_equal(st(x, w), list(mean = m, sd = sqrt(sum(w * (x - m)^2) / 4)))
  expect_equal(st(x), list(mean = 3, sd = sd(x)))
  expect_true(is.na(st(c(NA, NA), 1:2)$mean))
  expect_true(is.na(st(1:2, c(0, 0))$mean))
  expect_error(st(x, 1:2), "same length")
  expect_error(st(x, c(-1, 1, 1)), "nonnegative")

  rec <- NMAR:::create_nmar_scaling_recipe
  M <- cbind(a = x, k = 1)
  expect_warning(r <- rec(M, weights = w), "nearly constant")
  expect_equal(r$a$mean, m)
  expect_equal(r$k, list(mean = 1, sd = 1))
# a mask alone acts as weights; with weights it multiplies them
  A <- M[, "a", drop = FALSE]
  expect_equal(rec(A, weight_mask = c(TRUE, TRUE, FALSE))$a$mean, 1.5)
  expect_equal(rec(A, weights = w, weight_mask = c(1, 1, 0))$a$mean, 5 / 3)
  expect_error(rec(A, weight_mask = c(TRUE, NA, TRUE)), "NA")
  expect_error(rec(A, weight_mask = c(1, Inf, 1)), "finite")
  expect_error(rec(A, weight_mask = c(1, -1, 1)), "nonnegative")
  expect_error(rec(A, weights = w, weight_mask = 1:2), "same length")
  expect_error(rec(A, weights = c(0, 0, 0)), "no positive")
  expect_warning(u <- rec(cbind(a = c(NA_real_, NA, NA))), "undefined")
  expect_equal(u$a, list(mean = 0, sd = 1))
})

test_that("auxiliary means are scaled like their columns, and mismatches are refused", {
  p <- NMAR:::prepare_nmar_scaling
  Z <- cbind("(Intercept)" = 1, z = c(1, 2, 6))
  X <- cbind(x = c(0, 4, 8))
  s <- p(Z, X, c(x = 6), TRUE)
  expect_equal(s$mu_x[["x"]], (6 - 4) / 4)
  expect_equal(unname(s$X[, 1]), c(-1, 0, 1))
  expect_equal(p(Z, NULL, NULL, FALSE)$mu_x, numeric(0))
  expect_length(p(Z, NULL, NULL, TRUE)$mu_x, 0L)
  expect_error(p(Z, X[1:2, , drop = FALSE], c(x = 1), TRUE), "same number of rows")
  expect_error(p(Z, X, c(other = 1), TRUE), "do not match")
  v <- NMAR:::validate_and_apply_nmar_scaling
  expect_error(v(TRUE, TRUE, Z, X, c(other = 1)), "do not match")
  expect_error(v(TRUE, TRUE, Z, X[1:2, , drop = FALSE], c(x = 1)), "same number of rows")
  expect_error(v(TRUE, TRUE, Z, X, c(x = 1), weights = 1:2), "same length")
  expect_error(v(TRUE, TRUE, Z, X, c(x = 1), weight_mask = 1:2), "same length")
  bad <- NMAR:::validate_nmar_scaling_recipe
  expect_error(bad(list(1)), "list")
  expect_error(bad(list(list(mean = 1))), "sd")
})

test_that("trimming handles edge cases", {
  tr <- NMAR:::trim_weights
  expect_equal(tr(numeric(0), 1)$weights, numeric(0))
  expect_equal(tr(c(0, 0), 1)$weights, c(0, 0))
  expect_error(tr("a", 1), "numeric")
  expect_error(tr(1:2, 0), "cap")
  expect_error(tr(c(1, Inf), 1), "finite")
  expect_error(tr(c(1, -1), 1))
  expect_warning(z <- tr(c(5, 5, 0), 2), "Cannot preserve")
  expect_equal(z$weights, c(2, 2, 0))
})
