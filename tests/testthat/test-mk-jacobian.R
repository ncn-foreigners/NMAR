test_that("the complete Jacobian of the Morikawa-Kim equations equals numerical derivatives", {
  skip_if_not_installed("numDeriv")
  f <- nmar(y ~ x + z | x, hand_data(300), method = method_exptilt("morikawa"))
  d <- f$extra$fit$d
  xi <- f$extra$fit$xi
  sums <- function(xi) { q <- .q_mk(xi, d); colSums(q$R) + colSums(q$Rc) }
  J <- .jac_mk(xi, d)
  expect_equal(J, numDeriv::jacobian(sums, xi), tolerance = 1e-6)
  expect_equal(.jac_mk(xi, d, gamma_only = TRUE), J[, .idx_gamma(d)], tolerance = 1e-10)
})
