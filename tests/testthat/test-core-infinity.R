# The mean-score equations vanish as |gamma_y| grows; this is not a solution.
test_that("a limit at infinity is not reported as a solution of the mean-score equations", {
  skip_on_cran() # slow
  set.seed(79)
  n <- 500
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + .5 * x1 + .8 * x2 - .8 * (rexp(n) - 1)
  r <- runif(n) < plogis(.9 + .3 * x1 - .5 * y)
  d <- data.frame(y = ifelse(r, y, NA), x1, x2)
  w <- NULL
  p <- withCallingHandlers(
    NMAR:::ps_nmar(y ~ x1 + x2, ~x1, d, model = "respondents", method = "mip",
                   imputation = "mean"),
    warning = function(e) {
      w <<- c(w, conditionMessage(e))
      invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
  if (p$converged) {
    expect_lt(abs(p$estimates[["Y2"]] - mean(y)), .5)      # was 5.04 instead of 1.01
  } else {
    expect_match(w, "did not converge", all = FALSE)
    expect_true(is.na(p$estimates[["Y2"]]))
  }
})
