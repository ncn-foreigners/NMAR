# Argument `method` of nmar() and the outcome right of `|`
im_data <- function(n = 300) {
  set.seed(3)
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), g = sample(c("a", "b"), n, TRUE))
  d$y <- 1 + d$x1 + d$x2 + rnorm(n)
  d$y[runif(n) > plogis(1.5 - 0.5 * d$y)] <- NA
  d
}
est <- function(f) list(f$y_hat, f$se, coef(f))

test_that("a name, a function and its result give the same", {
  d <- im_data()
  for (m in c("calib", "el", "exptilt", "semiparametric", "selection")) {
    f <- get(paste0("method_", m))
    a <- nmar(y ~ x1 + x2 | x2, d, method = m)
    expect_equal(est(nmar(y ~ x1 + x2 | x2, d, method = f())), est(a), info = m)
    # third argument without a name
    expect_equal(est(nmar(y ~ x1 + x2 | x2, d, f)), est(a), info = m)
  }
  d$c <- factor(ifelse(d$y > 1, "high", "low"))
  d$h <- cut(d$x1, 3)
  a <- suppressWarnings(nmar(c ~ h | g, d, method = "exptilt_categorical"))
  expect_equal(a$y_hat, suppressWarnings(nmar(c ~ h | g, d, method = method_exptilt_categorical()))$y_hat)
  expect_s3_class(nmar(y ~ x1 + x2 | x2, d, method = "induced_logit"), "nmar_result_induced_logit")
})

test_that("every method has a function and can be found by its name", {
  k <- c(.methods_plain, names(.methods_options))
  e <- getNamespaceExports("NMAR")
  expect_setequal(grep("^method_", e, value = TRUE), paste0("method_", k))
  for (m in .methods_plain) {
    x <- .get_method(m)
    expect_identical(.method_name(x), m)
    expect_identical(.method_of_label(engine_name(x)), paste0("\"", m, "\""))
  }
})

test_that("wrong values of `method`", {
  d <- im_data(50)
  f <- function(...) nmar(y ~ x1 + x2 | x2, d, ...)
  expect_error(f(), "`method` is missing.*\"calib\", \"el\"")
  expect_error(f(method = "tilting"), "There is no method \"tilting\".*\"exptilt\"")
  expect_error(f(method = "multibc"), "needs options: method = method_multibc(response = list(...)", fixed = TRUE)
  expect_error(f(method = "multirobust"), "?method_multirobust", fixed = TRUE)
  for (m in list(NULL, NA_character_, 1, c("calib", "el"), list("calib"))) {
    expect_error(f(method = m), "must be the name of a method")
  }
  expect_error(f(method = method_multibc), "`response` is needed")
})

test_that("the outcome may stand right of |", {
  d <- im_data()
  for (m in c("calib", "el", "exptilt", "semiparametric", "selection")) {
    a <- nmar(y ~ x1 + x2 | x2, d, method = m)
    for (f in list(y ~ x1 + x2 | y + x2, y ~ x1 + x2 | x2 + y, y ~ x1 + x2 | (y + x2))) {
      b <- nmar(f, d, method = m)
      expect_equal(est(b), est(a), info = paste(m, deparse(f)))
      expect_equal(formula(b), f, ignore_attr = TRUE)
    }
    expect_equal(est(nmar(y ~ x1 | y, d, method = m)), est(nmar(y ~ x1, d, method = m)))
  }
  expect_equal(est(nmar(y ~ x1 + x2 | y + x2, d, method = "induced_logit")),
               est(nmar(y ~ x1 + x2 | x2, d, method = "induced_logit")))
  # a transformation as it is written on the left side
  d$z <- exp(d$y / 4)
  expect_equal(est(nmar(log(z) ~ x1 + x2 | log(z) + x2, d, method = "calib")),
               est(nmar(log(z) ~ x1 + x2 | x2, d, method = "calib")))
  expect_error(nmar(log(z) ~ x1 + x2 | z + x2, d, method = "calib"), "as it is written")
  expect_error(nmar(y ~ x1 + x2 | y * x2, d, method = "calib"), "only on its own")
  expect_error(nmar(y ~ y + x1 | x2, d, method = "calib"), "only on its own")
  f <- .drop_outcome(y ~ a | b + y + c * d)
  expect_identical(deparse(f), "y ~ a | b + c * d")
  expect_identical(.drop_outcome(y ~ a + b), y ~ a + b)
})

test_that("printed calls and options show the name of the method", {
  d <- im_data()
  f <- nmar(y ~ x1 | x2, d, method = "induced_logit")
  expect_output(print(summary(f)), "method = \"induced_logit\")", fixed = TRUE)
  expect_output(print(method_semiparametric(0.05)), "NMAR method: Semiparametric Response Model")
  expect_output(print(method_semiparametric(0.05)), "bandwidth: *0.05")
})

test_that("weights() and the reported mean, as described in the README", {
  d <- im_data()
  d$w <- runif(nrow(d), 1, 3)
  r <- !is.na(d$y)
  v <- transform(d[r, ], w = NULL)
  sel <- function(...) method_selection(...)
  same <- list("calib", "el", "selection", sel("likelihood"),
               method_multibc(list(~ y + x1, ~ y + x2), validation = v, bootstrap_reps = 2),
               method_multirobust(list(model_pair(~ y + x2, ~ x1 + x2)), bootstrap_reps = 2))
  other <- list("exptilt", "semiparametric", sel(imputation = TRUE))
  for (m in c(same, other)) {
    k <- if (is.character(m)) m else .method_name(m)
    f <- if (k %in% names(.methods_options)) y ~ x1 + x2 else y ~ x1 + x2 | x2
    a <- suppressWarnings(nmar(f, d, method = m))
    w <- weights(a)
    expect_length(w, sum(r))
    expect_equal(sum(w), 1)
    expect_equal(sum(weights(a, scale = "population")), nrow(d))
    e <- abs(sum(w * d$y[r]) - a$y_hat)
    if (any(vapply(same, identical, NA, m))) expect_lt(e, 1e-8) else expect_gt(e, 1e-5)
  }
  # sampling weights are part of the weights
  a <- nmar(y ~ x1 + x2 | x2, d, method = "calib", weights = w)
  expect_equal(sum(weights(a, scale = "population")), sum(d$w))
  expect_length(weights(nmar(y ~ x1 + x2 | x2, d, method = "induced_logit")), 0)
})
