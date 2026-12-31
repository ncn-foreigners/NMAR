# All other engines: names with a space give the same results (induced logit: its own file).
test_that("names with a space do not change results", {
  d <- hand_data(600)
  s <- stats::setNames(d, c("my y", "my x", "z", "my g", "w"))
  engines <- list(calib_engine(), tilt_engine(), selection_engine(), selection_engine("likelihood"),
                  el_engine(variance_method = "none"), exptilt_engine(variance_method = "none"))
  for (e in engines) {
    a <- nmar(y ~ x * z + g | x, d, engine = e)
    b <- nmar(`my y` ~ `my x` * z + `my g` | `my x`, s, engine = e)
    expect_equal(unname(b$y_hat), unname(a$y_hat), tolerance = 1e-8, info = class(e)[1])
    expect_equal(se(b), se(a), tolerance = 1e-6, info = class(e)[1])
    expect_equal(unname(coef(b)), unname(coef(a)), tolerance = 1e-6, info = class(e)[1])
  }
})
