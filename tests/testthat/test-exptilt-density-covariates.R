test_that("response covariates enter the outcome density (T9)", {
  skip_on_cran() # slow
  d <- gen_tilt(1500, 2)
  d$x1b <- d$x1
  a <- fit_tilt(y ~ x2 | x1, d)
  expect_equal(fit_tilt(y ~ x1 + x2 | x1, d)$y_hat, a$y_hat, tolerance = 1e-7)
# An aliased copy of a covariate changes nothing
  expect_equal(fit_tilt(y ~ x2 + x1b | x1, d)$y_hat, a$y_hat, tolerance = 1e-7)
  ref <- tilt_ref(d, "y", ~ x1 + x2, ~x1, type = "rki")
  expect_lt(abs(a$y_hat - ref$mean_weighted), 0.02)
})

test_that("tilting is close to unbiased when response depends on x1 (T9)", {
  skip_on_cran() # slow
# Without x1 in the density the mean of these estimates is about 1.09
  est <- vapply(1:20, function(s) fit_tilt(y ~ x2 | x1, gen_tilt(1000, s))$y_hat, numeric(1))
  expect_lt(abs(mean(est) - 1), 0.04)
})

test_that("a level seen only among nonrespondents is an error (T9)", {
  d <- gen_tilt(300, 3)
  d$g <- ifelse(is.na(d$y) & seq_len(300) %% 2 == 0, "b", "a")
  expect_error(fit_tilt(y ~ x2 + g | x1, d), "respondents")
})
