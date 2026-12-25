# Riddles, Kim and Im (2016): x1 (left of `|`) is in the response model, x2 is
# the instrument.
np <- function(formula, data, refusal = "Refusal", max_iter = 20000, ...) {
  nmar(formula, data, exptilt_nonparam_engine(refusal_col = refusal, max_iter = max_iter, ...))
}
shares <- function(fit, y) unname(prop.table(colSums(fit$data_final[y])))

test_that("the example of Appendix 3 is reproduced", {
  d <- data.frame(x1 = c("0", "1", "0", "1"), x2 = c("0", "0", "1", "1"),
                  y0 = c(1, 2, 0, 1), y1 = c(0, 1, 1, 1), m = c(0, 1, 2, 0))
  f <- expect_no_warning(np(y0 + y1 ~ x1 | x2, d, "m", tol_value = 1e-9))
  completed <- rowsum(as.matrix(f$data_final[c("y0", "y1")]), d$x1)
  pi <- rowsum(as.matrix(d[c("y0", "y1")]), d$x1) / completed
  expect_equal(unname(pi), rbind(c(1, 1 / 3), c(3 / 4, 1)), tolerance = 1e-5)
})

test_that("response covariates may have more than two levels", {
  skip_on_cran() # slow
  v <- voting
  v$Rest <- v$Voted_B + v$Other
  f <- expect_no_warning(np(Voted_A + Rest ~ Age_group | Gender, v))
  expect_true(f$converged)
# Table 10: proposed method 51.0, official result 51.2, no adjustment 48.5
  expect_equal(100 * shares(f, c("Voted_A", "Rest"))[1], 51.7, tolerance = 1e-3)
  expect_equal(sum(f$data_final[c("Voted_A", "Rest")]), sum(voting$Total))
  expect_equal(f$data_final$Age_group, v$Age_group)

  v$fac <- factor(v$Age_group)
  v$num <- as.integer(v$fac)
  expect_equal(np(Voted_A + Rest ~ fac | Gender, v)$data_final$Voted_A, f$data_final$Voted_A)
  expect_equal(np(Voted_A + Rest ~ num | Gender, v)$data_final$Voted_A, f$data_final$Voted_A)
})

test_that("a model that is not identified gives a warning", {
  skip_on_cran() # slow
# Two genders cannot identify the odds of three parties
  expect_warning(f <- np(Voted_A + Voted_B + Other ~ Age_group | Gender, voting), "not identified")
  expect_false(f$fit_stats$identified)
# Without an instrument
  expect_warning(g <- np(Voted_A + Voted_B + Other ~ Gender, voting), "not identified")
  expect_equal(sum(g$data_final[c("Voted_A", "Voted_B", "Other")]), sum(voting$Total))
  expect_false("(Intercept)" %in% names(g$data_final))
  h <- expect_no_warning(np(Voted_A + Voted_B + Other ~ Gender | Age_group, voting))
  expect_true(h$fit_stats$identified)
})

test_that("nonrespondents of a cell without respondents are not lost silently", {
  skip_on_cran() # slow
  v <- voting
  v[1, c("Voted_A", "Voted_B", "Other")] <- 0
  expect_error(np(Voted_A + Voted_B + Other ~ Gender | Age_group, v), "no respondents.*28")
  v$Refusal[1] <- 0
  f <- expect_no_warning(np(Voted_A + Voted_B + Other ~ Gender | Age_group, v))
  expect_equal(sum(f$data_final[c("Voted_A", "Voted_B", "Other")]), sum(v[c("Voted_A", "Voted_B", "Other", "Refusal")]))
})
