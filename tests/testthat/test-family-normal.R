test_that("nmar_family() with a normal distribution equals gaussian()", {
  skip_if_not_installed("distributions3", "0.3.0")
  d <- hand_data(800)
  nf <- nmar_family(function(mu, sigma) distributions3::Normal(mu, sigma), link = "identity")
  for (l in c("logit", "probit")) {
    a <- nmar(y ~ x + z | x, d, method = method_exptilt("riddles", l))
    b <- nmar(y ~ x + z | x, d, method = method_exptilt("riddles", l, family = nf))
    expect_equal(mean_se(b), mean_se(a), tolerance = 1e-5, info = l)
    expect_equal(unname(predict(b, d)), unname(predict(a, d)), tolerance = 1e-4, info = l)
  }
  ga <- nmar_gof(a, B = 5, seed = 1)$statistic
  expect_equal(nmar_gof(b, B = 5, seed = 1)$statistic[names(ga)], ga, tolerance = 1e-4)
})
