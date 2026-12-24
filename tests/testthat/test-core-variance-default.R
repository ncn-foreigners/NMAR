# Default target of the standard errors: the finite population with survey
# weights, a superpopulation without them.
test_that("the default depends on weights only", {
  d <- gen_core(7, n = 800)
  known <- c("(Intercept)" = nrow(d), x1 = 0, x2 = 0)
  f <- function(d, tot, ...) suppressMessages(
    ps_nmar(y ~ x1 + x2, ~ x1, d, tot, method = "chang_kott", model = "respondents",
            imputation = "mean", ...))
  for (tot in list("sample", known)) {
    a <- f(d, tot)
    expect_equal(a$sampling, "wr")
    b <- f(d, tot, sampling = "fixed")
    expect_equal(b$sampling, "fixed")
    expect_equal(a$estimates, b$estimates)
    expect_gt(a$se[["Y1_sandwich"]], b$se[["Y1_sandwich"]])
  }
  tot_w <- colSums(cbind("(Intercept)" = 1, d[c("x1", "x2")]) * d$w)
  expect_equal(f(d, tot_w, weights = "w")$sampling, "fixed")
  expect_equal(f(d, "sample", weights = "w")$sampling, "fixed")
})
