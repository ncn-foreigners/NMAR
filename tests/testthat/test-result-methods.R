# A result with known numbers: estimate 10, standard error 2, 7 degrees of freedom
res <- function(df = 7, survey = TRUE, se = 2, w = c(1, 3), n_total = 8, vcov = diag(c(0.25, 1))) {
  NMAR:::new_nmar_result(
    estimate = c(y = 10), estimate_name = "y", se = se, converged = TRUE,
    model = list(coefficients = c(a = 1, b = -2), vcov = vcov),
    weights_info = list(values = w, trimmed_fraction = 0),
    sample = list(n_total = n_total, n_respondents = 2L, is_survey = survey),
    inference = list(variance_method = "bootstrap", df = df, message = NA_character_),
    diagnostics = list(), meta = list(engine_name = "test"), extra = list())
}

test_that("intervals use t for designs and the normal distribution otherwise", {
  t7 <- 10 + c(-1, 1) * qt(0.975, 7) * 2
  z <- 10 + c(-1, 1) * qnorm(0.975) * 2
  expect_equal(as.numeric(confint(res())), t7)
  expect_equal(as.numeric(confint(res(df = NA_real_, survey = FALSE))), z)
  expect_equal(as.numeric(confint(res(), level = 0.8)), 10 + c(-1, 1) * qt(0.9, 7) * 2)
  td <- tidy(res())
  expect_equal(c(td$conf.low[1], td$conf.high[1]), t7)
  expect_equal(td$term, c("y", "a", "b"))
  expect_equal(td$std.error, c(2, 0.5, 1))
  expect_equal(td$p.value[2:3], 2 * pt(-c(2, 2), 7))
  expect_equal(tidy(res(df = NA_real_, survey = FALSE))$p.value[2:3], 2 * pnorm(-c(2, 2)))
  g <- glance(res())
  expect_equal(c(g$conf.low, g$conf.high), t7)
})

test_that("vcov is the squared standard error", {
  expect_equal(vcov(res()), matrix(4, 1, 1, dimnames = list("y", "y")))
  expect_true(is.na(vcov(res(se = NA_real_))))
  expect_true(all(is.na(confint(res(se = NA_real_)))))
})

test_that("weights are scaled to one or to the population", {
  expect_equal(as.numeric(weights(res())), c(0.25, 0.75))
  expect_equal(as.numeric(weights(res(), scale = "population")), c(2, 6))
  expect_length(weights(res(w = numeric(0))), 0L)
  bad <- res()
  bad$weights_info$values <- c(1, NA)
  expect_error(weights(bad), "Non-finite")
  bad$weights_info$values <- c(0, 0)
  expect_error(weights(bad), "Invalid weight sum")
  bad <- res()
  bad$sample$n_total <- NA_real_
  expect_error(weights(bad, scale = "population"), "N_pop")
})

test_that("coefficient tables of summaries follow the degrees of freedom", {
  s <- summary(res())
  expect_equal(coef(s)[["t value"]], c(2, -2))
  expect_equal(unname(confint(s, level = 0.9)), cbind(c(1, -2), c(1, -2)) + outer(c(0.5, 1), qt(c(0.05, 0.95), 7)),
               ignore_attr = TRUE)
  expect_equal(rownames(confint(s, parm = "b")), "b")
  expect_equal(rownames(confint(s, parm = 1)), "a")
  expect_null(confint(s, parm = "none"))
  n <- summary(res(vcov = NULL))
  expect_true(all(is.na(confint(n))))
  expect_equal(rownames(confint(n, parm = 2)), "b")
  expect_null(confint(n, parm = "none"))
  expect_true(all(is.na(coef(n)[["Std. Error"]])))
})
