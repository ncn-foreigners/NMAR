# Argument `method` of nmar(), the outcome right of `|`, and the old names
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
  for (m in c("calib", "el", "tilt", "semiparametric", "selection", "exptilt")) {
    f <- get(paste0("method_", m))
    k <- if (m == "exptilt") function() {
      set.seed(1)
      suppressWarnings(nmar(y ~ x1 + x2 | x2, d, method = m))
    } else function() nmar(y ~ x1 + x2 | x2, d, method = m)
    a <- k()
    set.seed(1)
    b <- suppressWarnings(nmar(y ~ x1 + x2 | x2, d, method = f()))
    expect_equal(est(a), est(b), info = m)
    # third argument without a name
    set.seed(1)
    b <- suppressWarnings(nmar(y ~ x1 + x2 | x2, d, f))
    expect_equal(est(a), est(b), info = m)
  }
  d$c <- factor(ifelse(d$y > 1, "high", "low"))
  d$h <- cut(d$x1, 3)
  a <- suppressWarnings(nmar(c ~ h | g, d, method = "categorical"))
  expect_equal(a$y_hat, suppressWarnings(nmar(c ~ h | g, d, method = method_categorical()))$y_hat)
  expect_s3_class(nmar(y ~ x1 + x2 | x2, d, method = "induced_logit"), "nmar_result_induced_logit")
})

test_that("every method has a function and can be found by its name", {
  k <- c(.methods_plain, names(.methods_options))
  e <- getNamespaceExports("NMAR")
  expect_setequal(grep("^method_", e, value = TRUE), paste0("method_", k))
  expect_true(all(paste0(k, "_engine") %in% e))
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
  expect_error(f(method = "tilting"), "There is no method \"tilting\".*\"tilt\"")
  expect_error(f(method = "mbc"), "needs options: method = method_mbc(response = list(...)", fixed = TRUE)
  expect_error(f(method = "multirobust"), "?method_multirobust", fixed = TRUE)
  expect_error(f(method = "exptilt_nonparam"), "refusal_col")
  for (m in list(NULL, NA_character_, 1, c("calib", "el"), list("calib"))) {
    expect_error(f(method = m), "must be the name of a method")
  }
  expect_error(f(method = method_mbc), "`response` is needed")
})

test_that("the outcome may stand right of |", {
  d <- im_data()
  for (m in c("calib", "el", "tilt", "semiparametric", "selection")) {
    a <- nmar(y ~ x1 + x2 | x2, d, method = m)
    for (f in list(y ~ x1 + x2 | y + x2, y ~ x1 + x2 | x2 + y, y ~ x1 + x2 | (y + x2))) {
      b <- nmar(f, d, method = m)
      expect_equal(est(b), est(a), info = paste(m, deparse(f)))
      expect_equal(formula(b), f, ignore_attr = TRUE)
    }
    expect_equal(est(nmar(y ~ x1 | y, d, method = m)), est(nmar(y ~ x1, d, method = m)))
  }
  set.seed(1)
  a <- suppressWarnings(nmar(y ~ x1 | x2, d, method = "exptilt"))
  set.seed(1)
  expect_equal(est(suppressWarnings(nmar(y ~ x1 | y + x2, d, method = "exptilt"))), est(a))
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

test_that("the old names give the same result with a warning", {
  d <- im_data()
  a <- nmar(y ~ x1 + x2 | x2, d, method = method_tilt(score = "riddles"))
  w <- testthat::capture_warnings(
    b <- nmar(y ~ x1 + x2 | x2, d, engine = tilt_engine(score = "riddles")))
  expect_length(w, 1)
  expect_match(w, "`engine` of nmar\\(\\) is now `method`.*method = \"tilt\"")
  expect_equal(est(b), est(a))
  expect_warning(e <- tilt_engine("riddles"), "tilt_engine\\(\\) is now method_tilt\\(\\)")
  expect_identical(e, method_tilt("riddles"))
  expect_equal(est(nmar(y ~ x1 + x2 | x2, d, e)), est(a))
  expect_warning(e <- mbc_engine(list(~ y), validation = d), "method = method_mbc\\(...\\)\\)")
  expect_warning(e <- exptilt_nonparam_engine(refusal_col = "R"), "method_exptilt_nonparam")
  for (m in .methods_plain) {
    e <- suppressWarnings(get(paste0(m, "_engine"))())
    expect_equal(e, get(paste0("method_", m))(), info = m)
  }
  expect_error(nmar(y ~ x1 + x2 | x2, d, method = "calib", engine = e), "old name")
})

test_that("printed calls and options show the name of the method", {
  d <- im_data()
  f <- suppressWarnings(nmar(y ~ x1 | x2, d, method = method_exptilt(variance_method = "none")))
  expect_output(print(summary(f)), "method = \"exptilt\")", fixed = TRUE)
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
               method_exptilt(variance_method = "none"),
               method_mbc(list(~ y + x1, ~ y + x2), validation = v, bootstrap_reps = 2),
               method_multirobust(list(model_pair(~ y + x2, ~ x1 + x2)), bootstrap_reps = 2))
  other <- list("tilt", "semiparametric", sel(imputation = TRUE))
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
