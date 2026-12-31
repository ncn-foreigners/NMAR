test_that("subsampling is announced (T8)", {
  d <- gen_tilt(500, 14)
  set.seed(1)
  expect_message(f <- fit_tilt(y ~ x2 | x1, d, sample_size = 300), "300 of 500")
  expect_output(print(f), "Sampled size: 300")
  expect_no_message(fit_tilt(y ~ x2 | x1, d, sample_size = 500))
})

test_that("printed numbers of units and respondents are those of the subsample", {
  d <- gen_tilt(500, 14)
  set.seed(1)
  f <- suppressMessages(fit_tilt(y ~ x2 | x1, d, sample_size = 300))
  r <- f$sample$n_respondents
  expect_lt(r, sum(!is.na(d$y)))
  expect_output(print(f), sprintf("Sample size: 300 of 500 (respondents: %d)", r), fixed = TRUE)
  expect_output(print(summary(f)), sprintf("Subsample: 300 \nRespondents in the subsample: %d", r), fixed = TRUE)
  g <- generics::glance(f)
  expect_equal(c(g$nobs, g$nobs_resp), c(300, r))
  # weights on the population scale refer to all rows
  expect_equal(sum(weights(f, scale = "population")), 500)

  all <- fit_tilt(y ~ x2 | x1, d, sample_size = 500)
  expect_output(print(all), sprintf("Sample size: 500 (respondents: %d)", sum(!is.na(d$y))), fixed = TRUE)
  expect_equal(generics::glance(all)$nobs, 500)
})

test_that("numbers of units in the trace messages", {
  d <- gen_tilt(500, 14)
  n <- sum(!is.na(d$y))
  set.seed(1)
  out <- utils::capture.output(suppressMessages(
    f <- nmar(y ~ x2 | x1, d, engine = exptilt_engine(variance_method = "none", sample_size = 300), trace_level = 1)
  ))
  out <- gsub(" +", " ", sub("^\\[INFO\\] *", "", out))
  r <- f$sample$n_respondents
  units <- function(n, N) c(sprintf("Respondents: %d (%.1f%%) ", n, 100 * n / N),
                            sprintf("Non-respondents: %d (%.1f%%) ", N - n, 100 * (N - n) / N))
  expect_identical(out[match("Total observations: 500 ", out) + 1:2], units(n, 500))
  expect_identical(out[match("Sampled size: 300 (sample_size=300) ", out) + 1:2], units(r, 300))
})

test_that("printed numbers of a subsample from a survey design", {
  skip_if_not_installed("survey")
  d <- gen_tilt(500, 14)
  d$w <- 2
  set.seed(1)
  des <- survey::svydesign(ids = ~1, weights = ~w, data = d)
  f <- suppressMessages(fit_tilt(y ~ x2 | x1, des, sample_size = 300))
  expect_output(print(f), sprintf("Sum of design weights: 1000\nSample size: 300 of 500 (respondents: %d)",
                                  f$sample$n_respondents), fixed = TRUE)
})
