# Data, engines and comparisons for test-interactions*.R

inter_data <- function(n = 700) {
  set.seed(11)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  z <- rnorm(n)
  g <- factor(sample(c("a", "b", "c"), n, TRUE))
  h <- factor(sample(c("p", "q"), n, TRUE))
  yt <- 1 + x1 + 0.5 * x2 + 0.6 * x1 * x2 + z + 0.5 * (g == "b") * x1 + rnorm(n)
  y <- yt
  y[runif(n) > plogis(1.2 - 0.4 * yt + 0.3 * x1 + 0.3 * x1 * x2)] <- NA
  d <- data.frame(y, x1, x2, z, g, h, w = runif(n, 1, 3), psu = rep(seq_len(n / 5), 5))
  d$x12 <- x1 * x2
  d$gb <- as.numeric(g == "b")
  d$gc <- as.numeric(g == "c")
  d$gb_x1 <- d$gb * x1
  d$gc_x1 <- d$gc * x1
  d$gh <- interaction(g, h)
  d
}

inter_engines <- function() {
  list(calib = method_calib(), morikawa = method_exptilt("morikawa"),
       riddles = method_exptilt("riddles"), calibration = method_selection("calibration"),
       likelihood = method_selection("likelihood"))
}

# The same mean, standard error and response coefficients
expect_same_fit <- function(a, b, info, tol = 1e-5, coefs = TRUE) {
  info <- paste(info)
  expect_true(a$converged, info = info)
  expect_equal(unname(a$y_hat), unname(b$y_hat), tolerance = tol, info = info)
  expect_equal(unname(se(a)), unname(se(b)), tolerance = 10 * tol, info = info)
  if (coefs) {
    expect_equal(sort(unname(coef(a))), sort(unname(coef(b))), tolerance = 10 * tol,
                 info = info)
  }
}
fits <- function(formulas, d, engine, ...) {
  lapply(formulas, function(f) suppressWarnings(nmar(f, d, method = engine, ...)))
}
