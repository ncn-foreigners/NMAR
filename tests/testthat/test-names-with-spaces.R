# All other engines: names with a space give the same results (induced logit: its own file).
test_that("names with a space do not change results", {
  d <- hand_data(600)
  s <- stats::setNames(d, c("my y", "my x", "z", "my g", "w"))
  engines <- list(method_calib(), method_tilt(), method_selection(), method_selection("likelihood"),
                  method_el(variance_method = "none"), method_exptilt(variance_method = "none"))
  for (e in engines) {
    a <- nmar(y ~ x * z + g | x, d, method = e)
    b <- nmar(`my y` ~ `my x` * z + `my g` | `my x`, s, method = e)
    expect_equal(unname(b$y_hat), unname(a$y_hat), tolerance = 1e-8, info = class(e)[1])
    expect_equal(se(b), se(a), tolerance = 1e-6, info = class(e)[1])
    expect_equal(unname(coef(b)), unname(coef(a)), tolerance = 1e-6, info = class(e)[1])
  }
})
