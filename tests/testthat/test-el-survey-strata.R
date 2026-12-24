strat_data <- function(n = 400) {
  set.seed(11)
  d <- data.frame(x = rnorm(n), a = rep(1:2, n / 2), b = rep(c("u", "v"), each = n / 2), w = runif(n, 1, 3))
  d$y <- 2 + 0.5 * d$x + 0.4 * d$a + rnorm(n)
  d$y[runif(n) > plogis(0.2 + 0.4 * d$y)] <- NA
  d
}
no_se <- function(...) el_engine(variance_method = "none", ...)

test_that("strata of a design enter as constraints with their weighted shares", {
  skip_if_not_installed("survey")
  d <- strat_data()
  one <- survey::svydesign(ids = ~1, strata = ~a, weights = ~w, data = d)
  f <- nmar(y ~ x, one, no_se())
  m <- f$diagnostics$auxiliary_means
  expect_equal(m[["x"]], weighted.mean(d$x, d$w))
  expect_equal(unname(m[grepl("strata", names(m))]), weighted.mean(d$a == 2, d$w))
# the weights reproduce the shares
  w <- weights(f)
  expect_equal(sum(w[d$a[!is.na(d$y)] == 2]), weighted.mean(d$a == 2, d$w), tolerance = 1e-6)
  g <- nmar(y ~ x, one, no_se(strata_augmentation = FALSE))
  expect_equal(names(g$diagnostics$auxiliary_means), "x")

  two <- survey::svydesign(ids = ~1, strata = ~a + b, weights = ~w, data = d)
  m2 <- nmar(y ~ x, two, no_se())$diagnostics$auxiliary_means
  expect_equal(unname(m2[-1]), unname(c(prop.table(tapply(d$w, interaction(d$a, d$b), sum)))[-1]))
})

test_that("strata are recovered from the call when the design does not store them", {
  skip_if_not_installed("survey")
  d <- strat_data(40)
  ex <- NMAR:::el_extract_strata_factor
  for (s in list(~a, ~a + b)) {
    D <- eval(bquote(survey::svydesign(ids = ~1, strata = .(s), weights = ~w, data = d)))
    stored <- ex(D)
    D$strata <- NULL
    expect_equal(as.character(ex(D)), as.character(stored))
  }
  D <- survey::svydesign(ids = ~1, weights = ~w, data = d)
  D$strata <- NULL
  expect_null(ex(D))
  D$call <- quote(svydesign(ids = ~1, strata = ~missing_column, data = d))
  expect_null(ex(D))
  expect_null(ex(d))
})

test_that("impossible totals and weights are refused", {
  skip_if_not_installed("survey")
  d <- strat_data(60)
  D <- survey::svydesign(ids = ~1, weights = ~w, data = d)
  expect_error(nmar(y ~ x, D, no_se(n_total = 5)), "must be >=")
  full <- d[!is.na(d$y), ]
  F <- survey::svydesign(ids = ~1, weights = ~w, data = full)
  expect_error(nmar(y ~ x, F, no_se()), "n_total")
  expect_error(nmar(y ~ x, F, no_se(n_total = 2 * sum(full$w))), "auxiliary_means")
  chk <- NMAR:::el_validate_survey_weights
  expect_error(chk("1", 1), "numeric")
  expect_error(chk(1:2, 3), "align")
  expect_error(chk(c(1, NA), 2), "finite")
  expect_error(chk(c(1, -1), 2), "nonnegative")
  expect_error(chk(c(0, 0), 2), "positive")
})
