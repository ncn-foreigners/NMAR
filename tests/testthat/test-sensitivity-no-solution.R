test_that("nmar_sensitivity() returns missing values where there is no solution", {
  f <- nmar(y ~ x + z | x, hand_data(), method = method_calib())
  expect_warning(p <- nmar_sensitivity(f, kappa = c(-50, 0, 50))$path, "No solution for kappa = -50, 50")
  expect_identical(p$converged, c(FALSE, TRUE, FALSE))
  expect_identical(is.na(p$mean), c(TRUE, FALSE, TRUE))
  expect_equal(p$mean[2], unname(f$y_hat), tolerance = 1e-8)
})
