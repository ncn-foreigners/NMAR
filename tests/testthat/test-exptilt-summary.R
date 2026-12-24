tilt_data <- function(n = 400) {
  set.seed(1)
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  d$y <- 1 + d$x + d$z + rnorm(n)
  d$y[runif(n) > plogis(1 + 0.3 * d$y)] <- NA
  d
}

test_that("summary, its print and its coefficients agree with the fit", {
  f <- nmar(y ~ x | z, tilt_data(), exptilt_engine(variance_method = "none", family = "logit"))
  s <- summary(f)
  expect_s3_class(s, "summary_nmar_result_exptilt")
  expect_equal(s$y_hat, f$y_hat[[1]])
  expect_equal(s$theta, coef(f))
  expect_true(all(is.na(s$conf_int)))
  out <- capture.output(r <- print(s))
  expect_identical(r, s)
  expect_match(out, "^y mean: 0\\.917", all = FALSE)
  expect_match(out, "Respondents: 312", all = FALSE)
  expect_false(any(grepl("CI", out)))
  for (k in names(coef(f))) expect_match(out, k, fixed = TRUE, all = FALSE)

  tab <- coef(s)
  expect_equal(rownames(tab), names(coef(f)))
  expect_equal(tab$y_hat, unname(coef(f)))
  expect_equal(dim(confint(s)), c(3L, 2L))
  expect_equal(rownames(confint(s, parm = "y")), "y")
})

test_that("the confidence interval of a summary uses the standard error and level", {
  set.seed(2)
  f <- nmar(y ~ x | z, tilt_data(200),
            exptilt_engine(variance_method = "bootstrap", bootstrap_reps = 5, family = "logit"))
  s <- summary(f, conf.level = 0.9)
  expect_equal(as.numeric(s$conf_int), f$y_hat[[1]] + c(-1, 1) * qnorm(0.95) * f$se)
  expect_output(print(s), "90% CI")
  expect_output(print(f), "Bootstrap")
})

test_that("summary prints tests of coefficients and missing results", {
  f <- nmar(y ~ x | z, tilt_data(), exptilt_engine(variance_method = "none", family = "logit"))
  g <- f
  g$model$vcov <- diag(c(0.04, 0.01, 0.09))
  b <- unname(coef(f))
  z <- b / c(0.2, 0.1, 0.3)
  tab <- coef(summary(g))
  expect_equal(tab[["Std. Error"]], c(0.2, 0.1, 0.3))
  expect_equal(tab[["Pr(>|z|)"]], 2 * pnorm(-abs(z)))
  expect_equal(unname(confint(summary(g))), cbind(b, b) + outer(c(0.2, 0.1, 0.3), qnorm(c(0.025, 0.975))),
               ignore_attr = TRUE)
  expect_output(print(summary(g)), "SE=0.2")
  g$inference$df <- 12
  expect_equal(coef(summary(g))[["Pr(>|t|)"]], 2 * pt(-abs(z), 12))
  expect_output(print(summary(g)), "t=")

  g$y_hat[] <- NA_real_
  g$model <- list(coefficients = NULL, vcov = NULL)
  g$extra <- NULL
  expect_output(print(summary(g)), "mean: NA")
  expect_output(print(summary(g)), "No response-model coefficients")
  expect_null(coef(summary(g)))
})
