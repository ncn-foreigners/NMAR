# Data for the tests of less common options: normal outcome, two numeric covariates, a factor.
hand_data <- function(n = 900, seed = 3) {
  set.seed(seed)
  x <- rnorm(n)
  z <- rnorm(n)
  g <- factor(sample(c("a", "b", "c"), n, TRUE))
  y <- 1 + 0.5 * x + z + rnorm(n)
  y[runif(n) > plogis(1.4 - 0.5 * y + 0.2 * x)] <- NA
  data.frame(y, x, z, g, w = runif(n, 1, 3))
}
mean_se <- function(f) unname(c(f$y_hat, se(f)))
