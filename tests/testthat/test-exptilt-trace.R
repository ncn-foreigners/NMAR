test_that("messages of exptilt_engine() do not change the result", {
  d <- hand_data(400)
  e <- exptilt_engine(variance_method = "none")
  a <- nmar(y ~ x + z | x, d, engine = e)
  out <- capture.output(b <- nmar(y ~ x + z | x, d, engine = e, trace_level = 3))
  expect_identical(b$y_hat, a$y_hat)
  expect_true(any(grepl("Selected distribution: +normal", out)))
})
