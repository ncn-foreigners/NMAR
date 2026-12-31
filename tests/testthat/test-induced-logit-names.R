# Names with a space must give the same results as plain names.
names_data <- function() {
  set.seed(1)
  n <- 400
  d <- data.frame(x = rnorm(n, 3, 2), z = rnorm(n), g = factor(sample(c("p q", "r"), n, TRUE)),
                  w = runif(n, 1, 2))
  d$y <- 1 + d$x + d$z + rnorm(n)
  d$y[runif(n) > plogis(1.5 - 0.3 * d$y + 0.2 * d$x)] <- NA
  d
}
with_spaces <- function(f) {
  s <- paste(deparse(f), collapse = "")
  for (v in c("x", "y", "g")) s <- gsub(paste0("\\b", v, "\\b"), paste0("`my ", v, "`"), s, perl = TRUE)
  stats::as.formula(s)
}
names_formulas <- list(y ~ x + z | z, y ~ z + x | x, y ~ x * z | x, y ~ x + I(x^2) + z | x + I(x^2),
                       y ~ g + x + z | g + x, y ~ x + z - 1 | x)

compare_names <- function(wrap, ...) {
  d <- names_data()
  s <- stats::setNames(d, sub("^([xyg])$", "my \\1", names(d)))
  for (f in names_formulas) for (st in c(TRUE, FALSE)) {
    e <- induced_logit_engine(standardize = st, on_failure = "error", ...)
    info <- paste(deparse(f), st)
    set.seed(2)
    a <- nmar(f, wrap(d), engine = e)
    set.seed(2)
    expect_no_warning(b <- nmar(with_spaces(f), wrap(s), engine = e))
    expect_equal(unname(b$y_hat), unname(a$y_hat), tolerance = 1e-10, info = info)
    expect_equal(unname(coef(b)), unname(coef(a)), tolerance = 1e-8, info = info)
    expect_equal(se(b), se(a), tolerance = 1e-8, info = info)
    expect_identical(gsub("my ", "", names(coef(b)), fixed = TRUE), names(coef(a)), info = info)
  }
}

test_that("induced logit: names with a space in a data frame", {
  compare_names(identity, variance_method = "none")
})

test_that("induced logit: names with a space in a survey design", {
  skip_if_not_installed("survey")
  compare_names(function(d) survey::svydesign(ids = ~1, weights = ~w, data = d), variance_method = "none")
})

test_that("induced logit: predictions of the outcome model with a space in a name", {
  d <- names_data()
  names(d)[names(d) == "x"] <- "my x"
  for (st in c(TRUE, FALSE)) {
    spec <- induced_logit_prepare_inputs(y ~ `my x` * z | z, d)
    m <- il_fit_mu_iid_core(spec, standardize = st)
    expect_equal(predict(m$mu_fit, newdata = d), m$mu_hat, tolerance = 1e-10)
    expect_identical(names(coef(m$mu_fit)), c("(Intercept)", "my x", "z", "my x:z"))
  }
})
