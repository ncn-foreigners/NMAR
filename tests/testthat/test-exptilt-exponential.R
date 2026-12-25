test_that("exponential density uses the mean, not the linear predictor (T2)", {
  set.seed(1)
  x <- runif(200, -1, 1)
  y <- rexp(200, 1 / exp(1.5 + 0.5 * x))
  model <- list(
    y_1 = y[1:150], data_for_y_obs = data.frame(x = x[1:150]),
    data_for_y_unobs = data.frame(x = x[151:200]),
    design_weights = rep(1, 200), respondent_mask = rep(c(TRUE, FALSE), c(150, 50)),
    y_dens = "exponential"
  )
  b <- coef(glm(y[1:150] ~ x[1:150], family = Gamma("log")))
  dens <- NMAR:::generate_conditional_density(model)$density_function
  y0 <- c(0.5, 2, 10)
  expect_equal(
    as.numeric(dens(y0, data.frame(x = c(-0.5, 0, 0.7)))),
    dexp(y0, 1 / exp(b[[1]] + b[[2]] * c(-0.5, 0, 0.7))),
    tolerance = 1e-6
  )
})

test_that("exponential tilting recovers the mean (T2)", {
  skip_on_cran() # slow
# y | x, R = 1 is exponential with mean m, so y | x, R = 0 has rate 1 / m + g
  v <- vapply(1:5, function(s) {
    set.seed(s)
    n <- 1500
    x <- runif(n, -1, 1)
    m <- exp(1.5 + 0.5 * x)
    g <- 0.15
    eo <- exp(1.2) * (1 / m) / (1 / m + g)
    r <- runif(n) < 1 / (1 + eo)
    y <- rexp(n, ifelse(r, 1 / m, 1 / m + g))
    d <- data.frame(y = ifelse(r, y, NA), x)
    c(fit_tilt(y ~ x, d, y_dens = "exponential")$y_hat, mean(y))
  }, numeric(2))
  expect_lt(abs(mean(v[1, ]) - mean(v[2, ])), 0.3)
})
