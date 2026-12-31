# With one parameter for each cell of the covariates all links describe the same model.
test_that("less common links equal the canonical link in a saturated outcome model", {
  d <- hand_data(800)
  set.seed(5)
  n <- nrow(d)
  d$h <- factor(sample(c("p", "q"), n, TRUE))
  p <- d$h == "p"
  observed <- function(y, b) ifelse(runif(n) < plogis(1.5 + b * y), y, NA)
  d$yg <- observed(rgamma(n, 4, 4 / exp(0.3 + 0.5 * p + 0.4 * (d$g == "b"))), -0.5)
  d$yb <- observed(rbinom(n, 1, plogis(-0.2 + 1.2 * p)), -0.8)
  d$yp <- observed(rpois(n, exp(0.2 + 0.8 * p)), -0.4)
  fit <- function(y, family) {
    mean_se(nmar(stats::reformulate("g * h | g", y), d, method = method_exptilt("riddles", family = family)))
  }
  for (l in c("inverse", "identity")) {
    expect_equal(fit("yg", stats::Gamma(l)), fit("yg", stats::Gamma("log")), tolerance = 1e-6, info = l)
  }
  for (l in c("probit", "cauchit", "cloglog")) {
    expect_equal(fit("yb", stats::binomial(l)), fit("yb", stats::binomial()), tolerance = 1e-6, info = l)
  }
  expect_equal(fit("yp", stats::poisson("sqrt")), fit("yp", stats::poisson()), tolerance = 1e-6)
})
