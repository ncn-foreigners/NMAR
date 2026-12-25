test_that("integer weights equal repeated rows for every density (T1)", {
  skip_on_cran() # slow
  skip_if_not_installed("survey")
  d <- gen_tilt(300, 5)
  set.seed(6)
  d$w <- sample(1:3, 300, TRUE)
  p <- plogis(0.2 + 0.8 * d$x2)
  d$yb <- ifelse(is.na(d$y), NA, as.numeric(d$y0 > 1))
  d$yp <- exp(d$y / 2)
  long <- d[rep(seq_len(300), d$w), ]
  des <- survey::svydesign(ids = ~1, weights = ~w, data = d)
  cases <- list(
    normal = y ~ x2 | x1, lognormal = yp ~ x2 | x1,
    exponential = yp ~ x2 | x1, binomial = yb ~ x2 | x1
  )
  for (dens in names(cases)) {
    a <- suppressWarnings(fit_tilt(cases[[dens]], des, y_dens = dens)) # one large weight
    b <- fit_tilt(cases[[dens]], long, y_dens = dens)
    expect_equal(a$y_hat, b$y_hat, tolerance = 1e-6, info = dens)
    expect_equal(coef(a), coef(b), tolerance = 1e-5, info = dens)
  }
})

test_that("informative weights enter the outcome density (T1)", {
  skip_if_not_installed("survey")
  set.seed(3)
  N <- 40000
  x1 <- rnorm(N)
  x2 <- rnorm(N)
  y <- 1 + 0.5 * x1 + 0.8 * x2 + rnorm(N, 0, 0.8)
  p <- plogis(-3 + 0.8 * (y - 1))
  p <- p * 700 / sum(p)
  i <- which(runif(N) < p)
  d <- data.frame(x1, x2, y, w = 1 / p)[i, ]
  d$y[runif(nrow(d)) > plogis(0.9 - 0.5 * d$y)] <- NA
  des <- survey::svydesign(ids = ~1, weights = ~w, data = d)
  ref <- tilt_ref(d, "y", ~ x1 + x2, ~x1, w = d$w, type = "rki")
  expect_lt(abs(fit_tilt(y ~ x2 | x1, des)$y_hat - ref$mean_weighted), 0.03)
})
