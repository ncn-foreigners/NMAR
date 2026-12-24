test_that("allowSingular reaches nleqslv (E4)", {
  expect_no_warning(out <- NMAR:::sanitize_nleqslv_control(list(allowSingular = TRUE, maxit = 7)))
  expect_equal(out, list(maxit = 7, allowSingular = TRUE)[names(out)])
  expect_true(out$allowSingular)
  set.seed(1)
  x1 <- rnorm(300)
  x2 <- rnorm(300)
  y <- 1 + 0.5 * x1 + 0.8 * x2 + rnorm(300)
  d <- data.frame(y = ifelse(runif(300) < plogis(0.9 - 0.5 * y), y, NA), x1, x2)
  f <- function(...) nmar(y ~ x1 + x2 | x1, d, el_engine(variance_method = "none", ...))$y_hat
  expect_no_warning(a <- f(control = list(allowSingular = TRUE)))
  expect_equal(a, f(), tolerance = 1e-8)
})
