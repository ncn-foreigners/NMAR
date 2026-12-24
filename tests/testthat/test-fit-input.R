nf <- function(...) NMAR:::nmar_fit(...)
fm <- function(...) NMAR:::fit_mean(...)

# The example of handoff/reference/proto.R
proto_data <- function() {
  set.seed(4)
  n <- 1500
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + .5 * x1 + .8 * x2 + rnorm(n, 0, .8)
  r <- runif(n) < plogis(.9 + .3 * x1 - .5 * y)
  data.frame(y = ifelse(r, y, NA), x1, x2, responded = as.numeric(r))
}

test_that("the response indicator is given or comes from missing values", {
  d <- proto_data()
  a <- nf(responded ~ y + x1, d, calib = ~ x1 + x2)
  b <- nf(~ y + x1, d, calib = ~ x1 + x2)
  expect_equal(coef(a), coef(b))
  expect_error(nf(y ~ y + x1, d, calib = ~ x1 + x2), "response indicator")
})

test_that("models that are not identified are errors", {
  d <- proto_data()
  expect_error(nf(responded ~ y + x1, d, calib = ~ x1),
               "not identified: 3 response parameters, 2 calibration variables")
  expect_error(nf(responded ~ y + x1, d, calib = ~ x1 + I(2 * x1)), "not identified")
  expect_error(nf(responded ~ y + I(2 * y), d, calib = ~ x1 + x2),
               "Linearly dependent terms in the response model")
})

test_that("input errors are clear", {
  d <- proto_data()
  expect_error(nf(responded ~ y | x1, d, calib = ~ x1 + x2), "is not used here")
  expect_error(nf(responded ~ y, d), "needs `calib`")
  expect_error(nf(responded ~ y, d, calib = ~ x1, method = "nothing"), "Unknown method")
  expect_error(nf(responded ~ y - 1, d, calib = ~ x1), "intercept")
  expect_error(nf(responded ~ y, d, calib = ~ x1 - 1), "intercept")
  expect_error(nf(responded ~ y, d, calib = ~ x1, totals = c("(Intercept)" = 1500)),
               "Missing totals: x1")
  expect_error(nf(responded ~ y, d[d$responded == 1, ], calib = ~ x1),
               "no nonrespondents")
  expect_error(nf(responded ~ y, d, calib = ~ x1, weights = rep(-1, 1500)), "positive")
})

test_that("a category without respondents is an error, not dropped silently", {
  d <- proto_data()
  d$g <- factor(ifelse(d$x2 > 1.5 & d$responded == 0, "c", ifelse(d$x1 > 0, "a", "b")))
  expect_error(nf(responded ~ y, d, calib = ~ g + x2),
               "gc: categories without respondents must be merged")
  # a redundant variable with a consistent total does no harm
  a <- nf(responded ~ y, d, calib = ~ x1 + x2 + I(x1 + x2))
  b <- nf(responded ~ y, d, calib = ~ x1 + x2)
  expect_equal(coef(a), coef(b))
})

test_that("the outcome must be one term of the response model", {
  d <- proto_data()
  inp <- function(f, o) NMAR:::.fit_input(f, d, NULL, o, NULL, NULL, "logit",
                                          gaussian(), NULL)
  x <- inp(responded ~ x1 + exp(y), exp(y) ~ x1 + x2)
  expect_identical(colnames(x$V), c("(Intercept)", "x1"))
  expect_identical(nrow(x$V), 1500L)
  expect_equal(unname(x$y), exp(d$y[d$responded == 1]))
  expect_equal(x$N, 1500)
  expect_error(inp(responded ~ x1 + y, exp(y) ~ x2), "exactly one term")
  expect_error(inp(responded ~ x1 * y, y ~ x2), "exactly one term")
})
