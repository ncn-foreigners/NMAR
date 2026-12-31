types <- c("nonrespondents", "respondents", "population", "response")

test_that("predict() with the data as new data equals predict() without new data", {
  d <- hand_data()
  fits <- list(
    exptilt = nmar(y ~ x + z | x, d, method = method_exptilt()),
    likelihood = nmar(y ~ x + z | x, d, method = method_selection("likelihood")),
    heckman = nmar(y ~ x + z | x + g, d, method = method_selection("heckman"))
  )
  for (k in names(fits)) for (t in types) {
    expect_equal(unname(predict(fits[[k]], d, type = t)), unname(predict(fits[[k]], type = t)),
                 tolerance = 1e-10, info = paste(k, t))
  }
  # rows are independent of each other
  expect_equal(unname(predict(fits$exptilt, d[5:9, ])), unname(predict(fits$exptilt, d))[5:9], tolerance = 1e-10)
})

test_that("Heckman's model: predictions follow from the outcome equation and give the mean", {
  d <- hand_data()
  f <- nmar(y ~ x + z | x + g, d, method = method_selection("heckman"))
  b <- f$extra$fit$outcome$coefficients[1:3]
  expect_equal(unname(predict(f, type = "population")), unname(drop(model.matrix(~ x + z, d) %*% b)),
               tolerance = 1e-8)
  expect_equal(mean(ifelse(is.na(d$y), predict(f), d$y)), unname(f$y_hat), tolerance = 1e-8)
})
