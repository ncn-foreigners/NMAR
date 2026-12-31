test_that("messages of method_exptilt() do not change the result", {
  d <- hand_data(400)
  e <- method_exptilt(variance_method = "none")
  a <- nmar(y ~ x + z | x, d, method = e)
  out <- capture.output(b <- nmar(y ~ x + z | x, d, method = e, trace_level = 3))
  expect_identical(b$y_hat, a$y_hat)
  expect_true(any(grepl("Selected distribution: +normal", out)))
})
