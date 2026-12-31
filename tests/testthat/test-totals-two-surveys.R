two_surveys <- function() {
  s1 <- survey::svydesign(ids = ~1, weights = ~w, data = hand_data(900, 8))
  s2 <- survey::svydesign(ids = ~1, weights = ~w, data = hand_data(700, 9))
  t1 <- survey::svytotal(~x, s1)
  t2 <- survey::svytotal(~z, s2)
  est <- c(coef(t1), coef(t2))
  V <- diag(c(vcov(t1), vcov(t2)))
  dimnames(V) <- list(names(est), names(est))
  d <- hand_data()
  list(d = d[!is.na(d$y), ], t1 = t1, t2 = t2, est = est, V = V, N = c("(Intercept)" = 900))
}

test_that("totals of two surveys: the surveys are independent", {
  skip_if_not_installed("survey")
  a <- two_surveys()
  for (e in list(method_calib, function(...) method_selection("calibration", ...))) {
    fit <- function(totals) nmar(y ~ x + z | x, a$d, method = e(totals = totals))
    two <- fit(list(a$N, a$t1, a$t2))
    one <- fit(list(a$N, nmar_totals(a$est, a$V)))
    known <- fit(c(a$N, a$est))
    expect_equal(mean_se(two), mean_se(one), tolerance = 1e-8)
    expect_equal(two$y_hat, known$y_hat, tolerance = 1e-8)
    expect_gt(se(two), 1.1 * se(known))
  }
})

test_that("weak-instrument intervals with estimated totals", {
  skip_if_not_installed("survey")
  a <- two_surveys()
  fit <- function(totals) nmar(y ~ x + z | x, a$d, method = method_calib(totals = totals))
  known <- fit(c(a$N, a$est))
  tiny <- fit(list(a$N, nmar_totals(a$est, a$V * 1e-10)))
  est <- fit(list(a$N, nmar_totals(a$est, a$V)))
  for (as in c("response", "shadow")) {
    ci <- lapply(list(known, tiny, est), function(f) c(nmar_weak_ci(f, assume = as)$mean))
    expect_equal(ci[[2]], ci[[1]], tolerance = 1e-6, info = as)
    expect_gt(diff(ci[[3]]), diff(ci[[1]]))
  }
})

test_that("print of nmar_totals()", {
  est <- c(x = 10, z = -5)
  V <- matrix(c(4, 0, 0, 9), 2, dimnames = list(names(est), names(est)))
  out <- capture.output(print(nmar_totals(est, V)))
  expect_match(out[1], "Totals")
  expect_match(out[3], "x +10 +2")
  expect_match(out[4], "z +-5 +3")
})
