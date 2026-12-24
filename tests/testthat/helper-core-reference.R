# Outcome and response both depend on x1; x2 is the instrument. E(y) = 1.
gen_core <- function(seed, n = 1500, link = plogis) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + 0.5 * x1 + 0.8 * x2 + rnorm(n, 0, 0.8)
  r <- runif(n) < link(0.9 + 0.3 * x1 - 0.5 * y)
  data.frame(y = ifelse(r, y, NA), x1, x2, w = runif(n, 1, 4))
}
