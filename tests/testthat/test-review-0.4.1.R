# Items 17 to 35 of the review of 0.4.0. Every block fails in 0.4.0.

r41 <- function(n = 600, seed = 1) {
  set.seed(seed)
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  d$full <- 1 + d$x1 + d$x2 + rnorm(n)
  d$y <- ifelse(runif(n) < plogis(1 + 0.3 * d$full + 0.3 * d$x2), d$full, NA)
  d
}
r41_f <- y ~ x1 + x2 | x2
r41_engines <- list(calib = calib_engine, tilt = tilt_engine, selection = selection_engine,
                    el = el_engine)

test_that("17: a loose tolerance is reduced, and wrong control values are errors", {
  skip_on_cran() # slow
  d <- r41()
  for (e in names(r41_engines)) {
    f <- r41_engines[[e]]
    ref <- nmar(r41_f, d, f())
    expect_warning(eng <- f(control = list(tol = 1)), "tol = 1 is too large", info = e)
    # with tol = 1 the starts were taken for solutions, "5 solutions" and a wrong mean
    expect_no_warning(a <- nmar(r41_f, d, eng))
    expect_equal(a$y_hat, ref$y_hat, tolerance = 1e-7, info = e)
    expect_equal(a$se, ref$se, tolerance = 1e-6, info = e)
    for (tol in list("a", 0, -1, NA, c(1e-9, 1e-10), Inf, NULL, TRUE)) {
      expect_error(f(control = list(tol = tol)), "`control`: tol must be", info = e)
    }
    for (m in list("a", 0, 2.5, NA, c(5, 6), Inf)) {
      expect_error(f(control = list(maxit = m)), "`control`: maxit must be a whole number",
                   info = e)
    }
    expect_error(f(control = list(n_gh = 3)), "n_gh must be a whole number of at least 5")
    expect_error(f(control = list(multistart = NA)), "multistart must be TRUE or FALSE")
  }
  expect_no_warning(calib_engine(control = list(tol = 1e-8, maxit = 200)))
})

test_that("18: options that must be TRUE or FALSE are checked", {
  for (v in list("yes", NA, c(TRUE, FALSE), 1, NULL)) {
    expect_error(selection_engine(imputation = v), "`imputation` must be TRUE or FALSE")
    expect_error(tilt_engine(informative = v), "`informative` must be TRUE or FALSE")
    expect_error(categorical_engine(interactions = v), "`interactions` must be TRUE or FALSE")
    if (!is.null(v)) {
      expect_error(selection_engine(informative = v), "`informative` must be TRUE or FALSE")
    }
  }
  expect_identical(selection_engine("heckman")$options$imputation, TRUE)
  expect_identical(selection_engine(informative = TRUE)$options$informative, TRUE)
  expect_null(selection_engine()$options$informative)
})

test_that("19: totals that are not finite or a population size that is not positive", {
  d <- r41()
  tot <- function(N = 1000, x1 = 0, x2 = 0) c("(Intercept)" = N, x1 = x1, x2 = x2)
  for (f in list(calib_engine, selection_engine)) {
    fit <- function(t) nmar(r41_f, d, f(totals = t))
    expect_error(fit(tot(x1 = Inf)), "`totals` must be finite: x1")
    expect_error(fit(tot(x2 = NA)), "`totals` must be finite: x2")
    expect_error(fit(tot(Inf)), "`totals` must be finite: (Intercept)", fixed = TRUE)
    for (N in c(0, -5)) expect_error(fit(tot(N)), "population size in `totals` must be positive")
    expect_error(fit(unname(tot())), "`totals` must be named")
    expect_error(fit("a"), "`totals` must be a named vector")
  }
  expect_error(nmar(r41_f, d, el_engine(auxiliary_means = c(x1 = Inf, x2 = 0))),
               "`auxiliary_means` must be finite: x1")
  expect_error(nmar(r41_f, d, el_engine(auxiliary_means = c(x1 = 0, x2 = NA))),
               "`auxiliary_means` must be finite: x2")
})

test_that("20: a formula without intercept is an error and not silently changed", {
  d <- r41()
  v <- transform(d[1:100, ], y = full)
  for (f in list(y ~ x1 + x2 - 1 | x2, y ~ 0 + x1 | x2, y ~ x1 | 0, y ~ x1 + x2 | x2 - 1,
                 y ~ x1 - 1)) {
    for (e in list(calib_engine(), tilt_engine(), selection_engine())) {
      expect_error(nmar(f, d, e), "have an intercept")
    }
    expect_error(nmar(f, transform(d, y = cut(y, 3)), categorical_engine()), "have an intercept")
  }
  expect_error(nmar(y ~ x1 + x2 - 1, d, mbc_engine(~ y + x1, v)), "have an intercept")
  # `| 1`, no response covariates, is a model with an intercept
  expect_equal(nmar(y ~ x1 | 1, d, calib_engine())$y_hat, nmar(y ~ x1, d, calib_engine())$y_hat)
})

test_that("21: negative weights of a design are an error for all engines", {
  skip_if_not_installed("survey")
  d <- r41()
  w <- rep(2, nrow(d))
  des <- function(w) survey::svydesign(ids = ~1, weights = w, data = d)
  bad <- des(replace(w, 1:3, -1))
  y3 <- transform(d, y = cut(y, 3))
  for (e in list(calib_engine(), tilt_engine(), selection_engine(), el_engine())) {
    expect_error(nmar(r41_f, bad, e), "negative")
  }
  expect_error(nmar(r41_f, survey::svydesign(ids = ~1, weights = replace(w, 1:3, -1), data = y3),
                    categorical_engine()), "negative")
  # zero weights are units outside a domain
  zero <- des(replace(w, 1:3, 0))
  expect_equal(nmar(r41_f, zero, calib_engine())$y_hat,
               nmar(r41_f, d[-(1:3), ], calib_engine())$y_hat, tolerance = 1e-8)
})

test_that("22: the confidence level must be one number between 0 and 1", {
  a <- nmar(r41_f, r41(), calib_engine())
  for (l in list(c(0.9, 0.95), 1.5, 0, 1, -1, "a", NA, NULL)) {
    expect_error(confint(a, level = l), "confidence level must be a number between 0 and 1")
    expect_error(confint(summary(a), level = l), "confidence level must be")
    expect_error(summary(a, conf.level = l), "confidence level must be")
    expect_error(tidy(a, conf.level = l), "confidence level must be")
  }
  expect_equal(unname(confint(a, level = 0.9)[1, ]), a$y_hat + c(-1, 1) * qnorm(0.95) * a$se)
})

test_that("23: fractions of bootstrap samples and starting values of the wrong form", {
  v <- transform(r41(100), y = full)
  p <- list(model_pair(~ y + x1, ~ x1 + x2))
  for (B in list(2.5, "5", NA, -1, c(5, 6), Inf, NULL)) {
    expect_error(mbc_engine(~ y + x1, v, bootstrap_reps = B), "non-negative whole number")
    expect_error(multirobust_engine(p, bootstrap_reps = B), "non-negative whole number")
  }
  expect_identical(multirobust_engine(p, bootstrap_reps = 5)$options$B, 5L)
  for (s in list(c(0, 0, 0), "a", list(1, 2))) {
    expect_error(el_engine(start = s), "`start` must be a list with `beta`")
  }
  d <- r41()
  for (b in list("a", c(0, 0), c(y = NA_real_), c(y = Inf))) {
    expect_error(nmar(r41_f, d, el_engine(start = list(beta = b))),
                 "start\\$beta must be a named vector of finite numbers")
  }
  expect_equal(nmar(r41_f, d, el_engine(start = list(beta = c(y = 0.1))))$y_hat,
               nmar(r41_f, d, el_engine())$y_hat, tolerance = 1e-8)
})

test_that("24: trace_level prints the steps of the new engines", {
  skip_on_cran() # slow
  d <- r41()
  v <- transform(r41(100, 2), y = full)
  y3 <- transform(d, y = cut(y, c(-Inf, 0, 2, Inf), labels = c("a", "b", "c")))
  run <- list(
    list(r41_f, d, calib_engine()), list(r41_f, d, tilt_engine()),
    list(r41_f, d, selection_engine()), list(r41_f, d, selection_engine("likelihood")),
    list(r41_f, d, el_engine()), list(r41_f, y3, categorical_engine()),
    list(y ~ x1 + x2, d, mbc_engine(~ y + x2, v, bootstrap_reps = 3)),
    list(y ~ x1 + x2, d, multirobust_engine(list(model_pair(~ y + x2, ~ x1 + x2)),
                                            bootstrap_reps = 3)))
  for (r in run) {
    lab <- class(r[[3L]])[1L]
    fit <- function(l) {
      set.seed(3)
      out <- capture.output(a <- suppressWarnings(nmar(r[[1L]], r[[2L]], r[[3L]], trace_level = l)))
      list(out = out, a = a)
    }
    o <- lapply(0:3, fit)
    expect_length(o[[1L]]$out, 0L)
    expect_match(o[[2L]]$out, paste(sum(!is.na(d$y)), "respondents of 600"), all = FALSE,
                 info = lab)
    expect_match(o[[2L]]$out, "Solved", all = FALSE, info = lab)
    n <- lengths(lapply(o, `[[`, "out"))
    expect_true(all(diff(n) > 0), info = paste(lab, paste(n, collapse = " ")))
    expect_match(o[[3L]]$out, "Response coefficients", all = FALSE, info = lab)
    for (k in 2:4) expect_equal(o[[k]]$a$y_hat, o[[1L]]$a$y_hat, info = lab)
  }
  out <- capture.output(suppressWarnings(
    nmar(r41_f, transform(d, y = ifelse(is.na(y), NA, ifelse(x2 > 0, 100, 0) + 1e-9 * x1)),
         calib_engine(control = list(maxit = 1)), trace_level = 1)))
  expect_match(out, "No solution", all = FALSE)
})

test_that("25: `validation` with missing values or without a variable", {
  d <- r41()
  v <- transform(r41(100, 2), y = full)
  fit <- function(v, f = y ~ x1 + x2) nmar(f, d, mbc_engine(~ y + x1, v, bootstrap_reps = 0))
  expect_error(fit(transform(v, y = replace(y, 3, NA))), "`validation` has missing values in y\\.")
  expect_error(fit(transform(v, y = replace(y, 3, NA), x2 = replace(x2, 1, NA))),
               "`validation` has missing values in y, x2\\.")
  expect_error(fit(v[c("x1", "x2")]), "`validation` does not have the variables y\\.")
  y <- rnorm(100)                                # an object of this name must not be used
  x2 <- rnorm(100)
  expect_error(fit(v["x1"]), "`validation` does not have the variables y, x2\\.")
})

test_that("26: an outcome that is not numeric is refused by all engines", {
  d <- r41()
  v <- transform(r41(100, 2), y = full)
  bad <- list(difftime = transform(d, y = as.difftime(y, units = "days")),
              Date = transform(d, y = as.Date("2020-01-01") + y),
              complex = transform(d, y = complex(real = y, imaginary = 0)))
  for (k in names(bad)) {
    for (e in list(calib_engine(), tilt_engine(), selection_engine(),
                   selection_engine("likelihood"))) {
      expect_error(nmar(r41_f, bad[[k]], e), paste("The outcome is of class", k), info = k)
    }
    expect_error(nmar(y ~ x1 + x2, bad[[k]], mbc_engine(~ y + x1, v)), "The outcome is of class")
    expect_error(nmar(r41_f, bad[[k]], el_engine()), "must be numeric")
  }
  a <- nmar(as.numeric(y, units = "days") ~ x1 + x2 | x2, bad$difftime, calib_engine())
  expect_equal(a$y_hat, nmar(r41_f, d, calib_engine())$y_hat)
})

test_that("27: an engine without parentheses", {
  d <- r41()
  expect_error(nmar(r41_f, d, calib_engine), "`engine` must be .*calib_engine\\(\\)")
  expect_error(nmar(r41_f, d, "calib"), "`engine` must be")
  expect_error(nmar(r41_f, d), "`engine` must be")
})

test_that("28: which means are the respondents' mean with weights()", {
  d <- r41()
  wm <- function(a) sum(weights(a) * d$y[!is.na(d$y)])
  for (e in list(calib_engine(), el_engine(), selection_engine(),
                 selection_engine("likelihood"))) {
    a <- nmar(r41_f, d, e)
    expect_equal(wm(a), a$y_hat, tolerance = 1e-10)
  }
  for (e in list(tilt_engine(), tilt_engine("riddles"), selection_engine(imputation = TRUE))) {
    a <- nmar(r41_f, d, e)
    expect_gt(abs(wm(a) - a$y_hat), 1e-4)        # expected values of nonrespondents
    expect_lt(abs(wm(a) - a$y_hat), a$se)
  }
})

test_that("29: messages do not use the names of the core, Y1 to Y3", {
  skip_if_not_installed("survey")
  set.seed(3)
  N <- 20000
  p <- data.frame(x1 = rnorm(N), x2 = rnorm(N))
  p$y <- 1 + p$x1 + p$x2 + rnorm(N)
  p$pr <- 1000 * exp(0.35 * p$y) / sum(exp(0.35 * p$y))
  d <- p[runif(N) < p$pr, ]
  d$y[runif(nrow(d)) > plogis(1.5 - 0.5 * d$y + 0.3 * d$x2)] <- NA
  des <- survey::svydesign(ids = ~1, probs = ~pr, data = d)
  msg <- character()
  a <- withCallingHandlers(nmar(r41_f, des, selection_engine(imputation = TRUE)),
                           warning = function(w) {
                             msg <<- c(msg, conditionMessage(w))
                             invokeRestart("muffleWarning")
                           })
  expect_match(msg, "means with imputed values are then biased .* informative = TRUE", all = FALSE)
  expect_false(any(grepl("Y[123]", msg)))
  expect_identical(a$diagnostics$y_mean, "imputation given the nonrespondents' covariates")
})

test_that("31: a clear message if there are no nonrespondents", {
  d <- transform(r41(), y = full)
  v <- d[1:100, ]
  y3 <- transform(d, y = cut(full, 3))
  p <- list(model_pair(~ y + x1, ~ x1 + x2))
  only <- "There are no nonrespondents: the outcome has no missing values\\.$"
  expect_error(nmar(r41_f, d, tilt_engine()), only)
  expect_error(nmar(r41_f, d, selection_engine("likelihood")), only)
  expect_error(nmar(y ~ x1 | x2, d, selection_engine("heckman")), only)
  expect_error(nmar(r41_f, y3, categorical_engine()), only)
  expect_error(nmar(y ~ x1 + x2, d, mbc_engine(~ y + x1, v)), only)
  expect_error(nmar(y ~ x1 + x2, d, multirobust_engine(p)), only)
  for (e in list(calib_engine(), selection_engine())) {
    expect_error(nmar(r41_f, d, e), "no nonrespondents.*give the population totals in `totals`")
  }
  tot <- c("(Intercept)" = 1000, x1 = 0, x2 = 0)
  expect_true(nmar(r41_f, d[!is.na(r41()$y), ], calib_engine(totals = tot))$converged)
})

test_that("33: intervals of shares stay between 0 and 1", {
  set.seed(8)
  n <- 1500
  g <- sample(0:3, n, TRUE)
  e <- cbind(1, exp(-3.2 + 0.6 * g), exp(1.5 - 1.1 * g))
  k <- 1 + rowSums(runif(n) > t(apply(e / rowSums(e), 1, cumsum)))
  d <- data.frame(y = ifelse(runif(n) < plogis(c(0.6, -0.3, 1)[k]), letters[k], NA), g = factor(g))
  a <- nmar(y ~ g | 1, d, categorical_engine())
  expect_true(all(is.finite(a$se)))
  expect_true(any(a$y_hat - qnorm(0.975) * a$se < 0))     # the old interval
  ci <- confint(a)
  expect_true(all(ci > 0 & ci < 1))
  expect_true(all(ci[, 1] < a$y_hat & a$y_hat < ci[, 2]))
  h <- qnorm(0.975) * a$se / (a$y_hat * (1 - a$y_hat))
  expect_equal(unname(ci), unname(cbind(plogis(qlogis(a$y_hat) - h), plogis(qlogis(a$y_hat) + h))))
  t <- tidy(a)
  expect_equal(t$conf.low[1:3], unname(ci[, 1]))
  expect_equal(t$conf.high[1:3], unname(ci[, 2]))
  expect_equal(unname(summary(a)$ci), unname(ci))
  # means keep the symmetric interval
  b <- nmar(r41_f, r41(), calib_engine())
  expect_equal(unname(confint(b)[1, ]), b$y_hat + c(-1, 1) * qnorm(0.975) * b$se)
})

test_that("34: induced logit without an estimate gives a warning with the reason", {
  d <- r41()
  e <- induced_logit_engine()
  expect_warning(a <- nmar(y ~ nothere | x2, d, e), "No induced logit estimate: .*nothere")
  expect_true(is.na(a$y_hat))
  expect_warning(nmar(log(y + 10) ~ x1 | x2, d, e), "No induced logit estimate: .*single variable")
  expect_warning(nmar(y ~ x1 | x2, transform(d, y = full), e), "No nonrespondents")
  expect_warning(nmar(y ~ x1 | x2, transform(d, x1 = replace(x1, 1, NA)), e), "fully observed")
  expect_error(nmar(y ~ nothere | x2, d, induced_logit_engine(on_failure = "error")), "nothere")
  expect_no_warning(b <- nmar(r41_f, d, e))
  expect_true(b$converged)
})

test_that("35: exptilt_engine() refuses outcomes that are not numbers", {
  skip_on_cran() # slow
  d <- r41()
  fit <- function(d, f = r41_f, ...) nmar(f, d, exptilt_engine(variance_method = "none", ...))
  expect_error(fit(transform(d, y = factor(y > 1))), "factor or text")
  expect_error(fit(transform(d, y = as.character(y > 1))), "factor or text")
  expect_error(fit(transform(d, y = as.difftime(y, units = "days"))), "class difftime")
  expect_equal(fit(transform(d, y = y > 1), y_dens = "binomial")$y_hat,
               fit(transform(d, y = as.numeric(y > 1)), y_dens = "binomial")$y_hat)
  expect_error(fit(transform(d, y = full)), "^There are no nonrespondents")
})

test_that("35: exptilt_engine() does not depend on the origin of the variables", {
  skip_on_cran() # slow
  d <- r41()
  fit <- function(d) nmar(r41_f, d, exptilt_engine(variance_method = "none"))
  ref <- fit(d)
  for (k in c(1e3, 1e5, 1e6)) {
    a <- fit(transform(d, y = y + k))
    expect_lt(abs(a$y_hat - k - ref$y_hat), 1e-4)
    expect_lt(abs(coef(a)[["y"]] - coef(ref)[["y"]]), 1e-4)
  }
  expect_lt(abs(fit(transform(d, x2 = x2 - 1e5))$y_hat - ref$y_hat), 1e-4)
})

test_that("35: exptilt_engine() does not run into extreme solutions with few respondents", {
  skip_on_cran() # slow
  gen <- function(seed) {
    set.seed(seed)
    d <- data.frame(x1 = rnorm(600), x2 = rnorm(600))
    d$y <- 1 + d$x1 + d$x2 + rnorm(600)
    d$y[runif(600) > plogis(-2 - 0.5 * d$y + 0.3 * d$x2)] <- NA
    d
  }
  # 0.4.0 differed by more than 1 from tilt_engine() in 6 of 45 such samples
  dif <- vapply(101:148, function(s) {
    d <- gen(s)
    suppressWarnings(nmar(r41_f, d, exptilt_engine(variance_method = "none"))$y_hat -
                       nmar(r41_f, d, tilt_engine("riddles"))$y_hat)
  }, 0)
  expect_true(all(is.finite(dif)))
  expect_lt(max(abs(dif)), 1)
})

test_that("35: exptilt_engine() does not run into an extreme solution for a 0/1 outcome", {
  # 0.4.0 gave a share of 1 with a coefficient of -355; 0.5 is the share in the full sample
  set.seed(119)
  d <- data.frame(x1 = rnorm(600), x2 = rnorm(600))
  y <- 1 + d$x1 + d$x2 + rnorm(600)
  d$y <- ifelse(runif(600) < plogis(-0.5 * y + 0.3 * d$x2), as.numeric(y > 1), NA)
  a <- nmar(r41_f, d, exptilt_engine(y_dens = "binomial", variance_method = "none"))
  expect_equal(a$y_hat, 0.5583, tolerance = 1e-3)
  expect_lt(abs(coef(a)[["y"]]), 5)
})

test_that("35: exptilt_engine() warns when its estimate is not reliable", {
  skip_on_cran() # slow
  d <- r41()
  fit <- function(d, f = r41_f) nmar(f, d, exptilt_engine(variance_method = "none"))
  expect_no_warning(fit(d))
  expect_warning(fit(d, y ~ x1 | x1), "There is no instrument")
  expect_warning(fit(transform(d, x1 = 3)), "There is no instrument")
  exact <- transform(d, y = ifelse(is.na(y), NA, 1 + x1 + x2 + 1e-4 * (y - 1 - x1 - x2)))
  expect_warning(fit(exact), "fewer than 3 respondents")
})
