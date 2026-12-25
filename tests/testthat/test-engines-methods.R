eng_data <- function(n = 600, seed = 1) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + x1 + x2 + rnorm(n)
  r <- runif(n) < plogis(1.5 - .5 * y)
  data.frame(y = ifelse(r, y, NA), x1, x2, g = factor(rep(c("a", "b"), length.out = n)),
             w = runif(n, 1, 5), r)
}
same <- function(e, f, tol = 1e-10) {
  m <- NMAR:::fit_mean(f, ~y)
  expect_equal(e$y_hat, m$mean, tolerance = tol)
  expect_equal(se(e), m$se, tolerance = tol)
  expect_equal(coef(e), coef(f), tolerance = tol)
  expect_equal(as.numeric(weights(e)), unname(f$weights) / sum(f$weights),
               tolerance = tol)
}

test_that("engines equal nmar_fit() with the formulas written out", {
  skip_on_cran() # slow
  d <- eng_data()
  nf <- function(...) NMAR:::nmar_fit(r ~ y + x2, d, ...)
  o <- y ~ x1 + x2
  k <- ~ x1 + x2
  run <- function(e) nmar(y ~ x1 | x2, d, e)
  same(run(calib_engine()), nf(calib = k))
  same(run(calib_engine(link = "probit", variance = "finite")),
       nf(calib = k, link = "probit", variance = "finite"))
  same(run(tilt_engine()), nf(outcome = o, method = "tilt", score = "morikawa"))
  same(run(tilt_engine("riddles")), nf(outcome = o, method = "tilt", score = "riddles"))
  same(run(selection_engine()), nf(outcome = o, calib = k, method = "selection"))
  same(run(selection_engine(imputation = TRUE)),
       nf(outcome = o, calib = k, method = "selection", imputation = TRUE))
  same(run(selection_engine("likelihood")),
       nf(outcome = o, method = "selection", estimator = "likelihood"))
  heck <- function(...) NMAR:::nmar_fit(r ~ y + x1 + x2, d, outcome = y ~ x1,
    link = "probit", method = "selection", estimator = "heckman", ...)
  same(suppressWarnings(nmar(y ~ x1 | x1 + x2, d, selection_engine("heckman"))),
       suppressWarnings(heck()))
  h <- suppressWarnings(nmar(y ~ x1 | x1 + x2, d,
                             selection_engine("heckman", imputation = FALSE)))
  expect_warning(same(h, suppressWarnings(heck(imputation = FALSE))),
                 "no finite variance.*imputation = TRUE")
})

test_that("a covariate may stand in both blocks", {
  d <- eng_data()
  a <- nmar(y ~ x1 | x2, d, calib_engine())
  b <- nmar(y ~ x1 + x2 | x2, d, calib_engine())
  expect_equal(b$y_hat, a$y_hat)
  expect_equal(coef(b), coef(a))
  expect_named(coef(nmar(y ~ x1 + x2 | g, d, calib_engine())), c("(Intercept)", "y", "gb"))
})

test_that("a design with known totals reports the size and the sum of weights", {
  skip_if_not_installed("survey")
  d <- eng_data()
  des <- survey::svydesign(ids = ~1, weights = ~w, data = d)
  tot <- c("(Intercept)" = 2000, x1 = 0, x2 = 0)
  a <- nmar(y ~ x1 | x2, des, calib_engine(totals = tot))
  same(a, NMAR:::nmar_fit(r ~ y + x2, des, calib = ~ x1 + x2, totals = tot))
  expect_output(print(a), paste0("Population size: 2000 \\(given\\), sum of weights: ",
                                 format(sum(d$w), digits = 10)))
  expect_equal(sum(weights(a, "population")), 2000)
  b <- nmar(y ~ x1 | x2, des, tilt_engine())
  expect_output(print(b), "(sum of weights)", fixed = TRUE)
  expect_true(is.finite(b$inference$df))
  expect_true(glance(b)$is_survey)
})

test_that("print, summary, tidy and glance work", {
  d <- eng_data()
  a <- nmar(y ~ x1 + g | x2, d, calib_engine())
  expect_output(print(a), "Instruments: x1, g")
  expect_output(print(a), "95% CI")
  s <- summary(a, conf.level = .9)
  expect_output(print(s), "90% CI")
  expect_output(print(s), "Test of the extra totals: J = ")
  expect_equal(nrow(coef(s)), 3)
  expect_equal(tidy(a)$estimate, c(a$y_hat, unname(coef(a))))
  expect_equal(glance(a)$nobs_resp, sum(d$r))
  expect_length(fitted(a), sum(d$r))
  expect_true(all(fitted(a) > 0 & fitted(a) <= 1))
  expect_output(print(tilt_engine("riddles")), "score: *riddles")
  expect_match(format(calib_engine("probit")), "link=probit")
  expect_output(print(nmar(y ~ x1 | x2, d, tilt_engine())), "Morikawa-Kim")
})

test_that("a fit without a solution is NA with a warning", {
  d <- eng_data()
  e <- calib_engine(totals = c("(Intercept)" = 600, x1 = 900, x2 = 0))
  expect_warning(a <- nmar(y ~ x1 | x2, d, e), "not solved")
  expect_false(a$converged)
  expect_true(is.na(a$y_hat) && is.na(se(a)))
  expect_length(weights(a), 0)
  expect_output(print(a), "NA, the equations have no solution")
  expect_output(print(summary(a)), "NA, the equations have no solution")
})

test_that("wrong input gives clear errors", {
  d <- eng_data()
  run <- function(f, e = calib_engine()) nmar(f, d, e)
  expect_error(run(y ~ x1 | x1), "instrument")
  expect_error(run(y ~ x1 | x1 + x2, selection_engine("likelihood")), "instrument")
  expect_error(run(y ~ x1 + x2 | x1, selection_engine("heckman")), "only right")
  expect_error(run(y ~ x1 | y), "do not repeat")
  expect_error(run(y ~ . | x2), "without `.`", fixed = TRUE)
  expect_error(run(y ~ x1 + offset(x2)), "offsets")
  expect_error(run(y ~ x1 | zz), "zz")
  expect_error(calib_engine(control = list(foo = 1)), "foo")
  expect_error(calib_engine(control = 5), "named list")
  expect_error(calib_engine(variance = "x"), "should be one of")
  expect_error(selection_engine("heckman", link = "logit"), "probit")
  expect_error(selection_engine("likelihood", totals = c(a = 1)), "calibration")
  expect_error(mbc_engine(~ y + x2, d, bootstrap_reps = -1), "non-negative")
  skip_if_not_installed("survey")
  des <- survey::svydesign(ids = ~1, weights = ~w, data = d)
  expect_error(nmar(y ~ x1 + x2, des, mbc_engine(~ y + x2, d[d$r, ])), "designs")
  expect_error(nmar(y ~ x1 + x2, des, multirobust_engine(model_pair(~ y + x2, ~ x1))),
               "designs")
})

test_that("mbc_engine() equals nmar_fit() and repeats with a seed", {
  d <- eng_data(400)
  v <- eng_data(80, 2)
  v$y <- 1 + v$x1 + v$x2 + rnorm(80)
  l <- list(main = ~ y + x2, other = ~ x1 + y)
  e <- mbc_engine(l, v, link = c("logit", "probit"), bootstrap_reps = 5)
  set.seed(1)
  a <- nmar(y ~ x1 + x2, d, e)
  set.seed(1)
  b <- NMAR:::nmar_fit(r ~ y, d, calib = ~ x1 + x2, outcome = y ~ x1 + x2,
                       method = "mbc", response = l, links = c("logit", "probit"),
                       validation = v, B = 5L)
  same(a, b)
  expect_output(print(a), "multiple bias calibration")
  expect_output(print(a), "main: y + x2 (logit)\n  other: y + x1 (probit)", fixed = TRUE)
  expect_false(any(grepl("Response model:|Instruments", capture.output(print(a)))))
  expect_output(print(e), "logit, probit.*2 [(]main, other[)]")
  f <- nmar(y ~ x1 + x2, d, mbc_engine(~ y + x2, v, outcome = ~ x1, bootstrap_reps = 0))
  expect_true(is.na(se(f)))
  expect_equal(names(coef(f)), c("(Intercept)", "y", "x2"))
  expect_equal(f$extra$fit$outcome[1:2], coef(lm(y ~ x1, v)))
})

test_that("multirobust_engine() equals nmar_fit() and repeats with a seed", {
  d <- eng_data(400)
  p <- list(main = model_pair(~ y + x2, ~ x1 + x2), simple = model_pair(~ y + x1, ~ x1))
  e <- multirobust_engine(p, bootstrap_reps = 5)
  set.seed(1)
  a <- nmar(y ~ x1 + x2, d, e)
  set.seed(1)
  b <- NMAR:::nmar_fit(r ~ y, d, calib = ~ x1 + x2, outcome = y ~ 1,
                       method = "multirobust", pairs = lapply(p, unclass), B = 5L)
  same(a, b)
  expect_output(print(a), "multiply robust calibration")
  expect_output(print(a), "simple: response y + x1 (logit), outcome x1 (gaussian): ",
                fixed = TRUE)
  expect_output(print(a), "Largest weight of a respondent: [0-9.]+%")
  expect_output(print(summary(a)), "Response models:.*main: y .*simple: x1 ")
  expect_output(print(e), "Multiply Robust Calibration.*bootstrap.*2 [(]main, simple[)]")
  expect_null(a$extra$fitted_values)                  # weights are not 1 / p
  # the order does not matter, except for the bootstrap samples
  o <- function(p, ...) nmar(y ~ x1 + x2, d, multirobust_engine(p, bootstrap_reps = 0, ...))
  expect_equal(o(rev(p))$y_hat, a$y_hat, tolerance = 1e-8)
  expect_true(is.na(se(o(p))))
  # a pair with its own link and family; one pair without a list
  q <- model_pair(~ y + x2, ~ x1 + x2, link = "probit", family = gaussian())
  expect_equal(o(q)$y_hat, o(p[1], link = "probit")$y_hat)
  expect_output(print(q), "y \\+ x2 [(]probit[)]\nOutcome model: x1 \\+ x2 [(]gaussian[)]")
  a <- nmar(log(exp(y)) ~ x1 + x2, d, multirobust_engine(
    list(model_pair(~ log(exp(y)) + x2, ~ x1 + x2), model_pair(~ log(exp(y)) + x1, ~ x1)),
    bootstrap_reps = 0))
  expect_equal(a$y_hat, NMAR:::fit_mean(b, ~y)$mean)
  # response at random in the only pair: the weights reproduce the mean of the predictions
  a <- o(model_pair(~ x1, ~ x1 + x2))
  l <- lm(y ~ x1 + x2, d)
  expect_equal(a$diagnostics$pairs$mean, mean(predict(l, d)))
  expect_equal(sum(weights(a) * fitted(l)), mean(predict(l, d)))
  expect_length(coef(a), 0)
  expect_output(print(summary(a)), "response x1 (logit)", fixed = TRUE)
})

test_that("mistakes in lists of models give clear errors", {
  d <- eng_data(200)
  v <- d[d$r, ]
  p <- model_pair(~ y + x2, ~ x1 + x2)
  run <- function(f, e) nmar(f, d, e)
  expect_error(multirobust_engine(), "list of pairs")
  expect_error(multirobust_engine(p, p), "list of pairs")
  expect_error(multirobust_engine(list(~ y + x2, ~ x1)), "list of pairs")
  expect_error(multirobust_engine(list(a = p, a = p)), "must differ")
  expect_error(multirobust_engine(p, bootstrap_reps = -1), "non-negative")
  expect_error(model_pair(~ y + x2), "both models")
  expect_error(model_pair(y ~ x2, ~ x1), "`response` must be a one-sided")
  expect_error(model_pair(~ y + x2, "x1"), "`outcome` must be a one-sided")
  expect_error(model_pair(~ y, ~ x1, link = "identity"), "should be one of")
  expect_error(model_pair(~ y, ~ x1, family = quasi()), "Supported families")
  expect_error(mbc_engine(), "`response` is needed")
  expect_error(mbc_engine(~ y + x2), "`validation`")
  expect_error(mbc_engine(v, ~ y + x2), "one-sided")
  expect_error(mbc_engine(list(~ y, ~ y + x1), v, link = c("logit", "logit", "probit")),
               "one for each")
  expect_error(mbc_engine(~ y, v, outcome = y ~ x1), "`outcome` must be a one-sided")
  for (e in list(mbc_engine(~ y + x2, v), multirobust_engine(p))) {
    expect_error(run(y ~ x1 | x2, e), "without `|`", fixed = TRUE)
    expect_error(run(y ~ x1 + y, e), "response models only")
    expect_error(run(y ~ x1 + zz, e), "not found in `data`: zz")
  }
  expect_error(run(y ~ x1, multirobust_engine(model_pair(~ y + zz, ~ x1))), "not found.*zz")
  expect_error(run(y ~ x1, mbc_engine(~ y, v, outcome = ~ y)), "response models only")
  d$x2[which(is.na(d$y))[1]] <- NA
  for (e in list(mbc_engine(~ y + x2, v), multirobust_engine(p))) {
    expect_error(run(y ~ x1, e), "covariates of all units.*values in x2")
  }
})

test_that("integer outcomes and covariates give the results of numeric ones", {
  skip_on_cran() # slow
  set.seed(12)
  n <- 1500
  d <- data.frame(x1 = sample(0:3, n, TRUE), x2 = sample(0:1, n, TRUE))
  d$y <- rpois(n, exp(.6 + .3 * d$x1 + .2 * d$x2))
  val <- d[1:300, ]
  d$y[runif(n) > plogis(1.8 - .25 * d$y)] <- NA
  num <- function(d) as.data.frame(lapply(d, as.numeric))
  expect_type(d$y, "integer")
  eng <- list(calib_engine(), tilt_engine("riddles", family = poisson()),
              selection_engine(family = poisson()), el_engine(), categorical_engine("cells"),
              multirobust_engine(list(model_pair(~ y + x2, ~ x1 + x2),
                                      model_pair(~ y + x2, ~ x1)),
                                 family = poisson(), bootstrap_reps = 0),
              mbc_engine(~ y + x2, val, bootstrap_reps = 0))
  for (e in eng) {
    m <- if (e$variance_method == "bootstrap") y ~ x1 + x2 else y ~ x1 + x2 | x2
    f <- function(d) suppressWarnings(nmar(m, d, e))
    D <- d
    if (engine_name(e) == "categorical_tilting") D$y <- as.integer(d$y > 2)
    a <- f(D)
    expect_true(all(is.finite(a$y_hat)))
    expect_equal(a$y_hat, f(num(D))$y_hat)
    expect_equal(a$se, f(num(D))$se)
  }
})
