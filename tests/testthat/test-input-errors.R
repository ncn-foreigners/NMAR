# Errors a user can cause; the message must name the problem.
test_that("the number of bootstrap replicates must be one positive integer", {
  for (b in list(Inf, NA, 2.5, "a", c(5, 6), 0, -1, NULL)) {
    expect_error(method_el(variance_method = "bootstrap", bootstrap_reps = b), "'bootstrap_reps' must be", info = deparse(b))
  }
  expect_no_warning(method_el(bootstrap_reps = 10))
  for (b in list(NA, c(TRUE, FALSE), "yes", NULL)) {
    expect_error(method_el(standardize = b), "'standardize' should be", info = deparse(b))
  }
})

test_that("argument checks accept valid values and refuse others", {
  ns <- asNamespace("NMAR")
  num <- ns$validator_assert_positive_number
  expect_null(num(1, "a"))
  expect_null(num(Inf, "a", allow_infinite = TRUE))
  expect_error(num(Inf, "a"), "finite")
  expect_error(num(-1, "a"), "positive")
  expect_error(num(c(1, 2), "a"), "single")
  expect_error(ns$validator_assert_logical(1, "a"), "logical")
  expect_error(ns$validator_assert_scalar_numeric("1", "a"), "finite numeric scalar")
  expect_null(ns$validator_assert_scalar_numeric(NA_real_, "a", allow_na = TRUE))
  expect_error(ns$validator_assert_scalar_character("", "a"), "non-empty")
  expect_error(ns$validator_assert_matrix_ncol(1:3, 1, "a"), "matrix")
  expect_error(ns$validator_assert_matrix_ncol(diag(2), 3, "a"), "expected 3")
  expect_error(ns$validator_assert_named_numeric(1:2, "a"), "names")
  expect_error(ns$validator_assert_named_numeric(NULL, "a", allow_null = FALSE), "not NULL")
  expect_error(nmar(~x, data.frame(x = 1), method_el()), "two-sided")
  expect_error(nmar(y ~ x, list(x = 1), method_el()), "data.frame or survey.design")
})

test_that("tilting refuses unusable outcomes and covariates", {
  set.seed(3)
  d <- data.frame(x = rnorm(50), z = rnorm(50))
  d$y <- d$x + rnorm(50)
  full <- d
  d$y[1:15] <- NA
  e <- method_exptilt(variance_method = "none")
  expect_error(nmar(y ~ x, full, e), "no nonrespondents")
  expect_error(nmar(y ~ x | z, transform(d, z = replace(z, 1, NA)), e), "^Missing values in: z\\.")
  expect_error(nmar(y ~ x | z, transform(d, x = replace(x, 1, Inf)), e), "^Infinite values in: x\\.")
  expect_error(nmar(y ~ x, transform(d, y = replace(y, 20, Inf)), e), "^Infinite values in: y\\.")
  expect_error(nmar(y + z ~ x, d, e), "single outcome|outcome")
})

test_that("EL refuses unusable outcomes and formulas", {
  d <- data.frame(x = c(1, 3, 2, 5, 4), y = c(1, 2, NA, 4, 3), g = c("a", "b", NA, "a", "b"))
  f <- function(formula, data = d) nmar(formula, data, method_el(variance_method = "none"))
  expect_error(f(nope ~ x), "not found")
  expect_error(f(y ~ x | x | x), "at most two")
  expect_error(f(I(y + x) ~ x), "only one outcome")
  expect_error(f(log(y - 2) ~ x), "NA/NaN|finite")
  expect_error(f(g ~ x), "numeric")
  expect_error(f(y ~ x, transform(d, y = NA_real_)), "No respondents")
  expect_error(f(y ~ x + y), "outcome cannot appear")
  expect_error(f(y ~ x | y:x), "Outcome cannot appear")
  expect_equal(f(y ~ x | y)$y_hat, f(y ~ x)$y_hat)      # y alone: the same model
  expect_error(f(y ~ x + offset(x)), "ffset")
})

test_that("induced logit refuses unusable outcomes and formulas", {
  set.seed(4)
  d <- data.frame(x = rnorm(40), z = rnorm(40))
  d$y <- 1 + d$x + rnorm(40)
  full <- d
  d$y[1:12] <- NA
  f <- function(formula, data = d, ...) nmar(formula, data, method_induced_logit(on_failure = "error", ...))
  expect_error(f(y ~ x, full), "No nonrespondents")
  expect_error(f(y ~ x, transform(d, y = NA_real_)), "No respondents")
  expect_error(f(y ~ x, transform(d, y = y > 0)), "logical")
  expect_error(f(y ~ x, transform(d, y = factor(y > 0))), "factor")
  expect_error(f(y ~ x, transform(d, y = as.character(y))), "numeric")
  expect_error(f(y ~ x, transform(d, y = replace(y, 20, Inf))), "finite")
  expect_error(f(log(y) ~ x), "single variable")
  expect_error(f(y ~ x | z | z), "at most two")
  expect_error(f(y ~ .), "not supported")
  expect_error(f(y ~ x | 0 + z), "intercept")
  for (std in c(TRUE, FALSE)) expect_error(f(y ~ x + I(2 * x), standardize = std), "rank deficiency")
  bad <- transform(d, ..nmar_mu_hat.. = x)
  names(bad)[4] <- "..nmar_mu_hat.."
  expect_error(f(y ~ `..nmar_mu_hat..`, bad), "reserved")
})
