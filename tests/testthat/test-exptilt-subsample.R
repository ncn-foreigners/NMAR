test_that("subsampling is announced (T8)", {
  d <- gen_tilt(500, 14)
  set.seed(1)
  expect_message(f <- fit_tilt(y ~ x2 | x1, d, sample_size = 300), "300 of 500")
  expect_output(print(f), "Sampled size: 300")
  expect_no_message(fit_tilt(y ~ x2 | x1, d, sample_size = 500))
})
