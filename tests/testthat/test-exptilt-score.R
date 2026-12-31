# Mean score equations with fractional weights (Riddles, Kim and Im, 2016)

test_that("the score equals the sums over all pairs of nonrespondents and respondents", {
  set.seed(1)
  n1 <- 7
  n0 <- 5
  y <- rnorm(n1)
  R <- rep(c(TRUE, FALSE), c(n1, n0))[c(12:1)]
  w <- runif(n1 + n0, 1, 3)
  f <- matrix(runif(n0 * n1), n0)
  C <- runif(n1, 1, 2)
  for (link in c("logit", "probit")) for (z in list(NULL, c("a", "b"))) {
    x <- as.data.frame(matrix(rnorm((n1 + n0) * length(z)), n1 + n0, length(z),
                              dimnames = list(NULL, z)))
    x1 <- x[R, , drop = FALSE]
    x0 <- x[!R, , drop = FALSE]
    m <- structure(list(data_1 = cbind(x1, y = y), data_0 = cbind(x0, y = rep(NA_real_, n0)),
                        y_1 = y, cols_delta = as.character(z), respondent_mask = R,
                        design_weights = w, f_matrix_nieobs = f, C_matrix_nieobs = matrix(C),
                        family = if (link == "logit") logit_family() else probit_family()),
                   class = "nmar_exptilt")
    th <- c(0.4, c(0.3, -0.2)[seq_along(z)], -0.5)
    F <- if (link == "logit") plogis else pnorm
    dF <- if (link == "logit") dlogis else dnorm
    s <- numeric(length(th))
    for (i in seq_len(n1)) {
      u <- c(1, unlist(x1[i, ]), y[i])
      e <- sum(u * th)
      s <- s + w[R][i] * dF(e) / F(e) * u
    }
    for (i in seq_len(n0)) {
      a <- 0
      b <- 0
      for (j in seq_len(n1)) {
        u <- c(1, unlist(x0[i, ]), y[j])
        e <- sum(u * th)
        k <- (1 - F(e)) / F(e) * f[i, j] / C[j]
        a <- a - k * dF(e) / (1 - F(e)) * u
        b <- b + k
      }
      s <- s + w[!R][i] * a / b
    }
    expect_equal(as.numeric(step_func(m, th)), unname(s), tolerance = 1e-12)
  }
})
