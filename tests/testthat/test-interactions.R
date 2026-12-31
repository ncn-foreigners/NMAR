# Interactions in both models. Most tests compare a formula with an interaction with the
# same model written with product columns or with one factor for all combinations.

test_that("an interaction in the response model equals a product column", {
  d <- inter_data()
  for (k in names(e <- inter_engines())) {
    r <- fits(list(y ~ z | x1 + x2 + x12, y ~ z | x1 * x2, y ~ z | x2 * x1,
                   y ~ z | (x1 + x2)^2, y ~ z | x1 + x2 + I(x1 * x2)), d, e[[k]])
    for (i in 2:5) expect_same_fit(r[[i]], r[[1L]], paste(k, i))
    expect_true("x1:x2" %in% names(coef(r[[2L]])))
  }
})

test_that("an interaction only left of `|` is an instrument", {
  d <- inter_data()
  for (k in names(e <- inter_engines())) {
    r <- fits(list(y ~ x12 | x1 + x2, y ~ x1 * x2 | x1 + x2, y ~ x2:x1 | x1 + x2,
                   y ~ x1:x2 | x2 + x1), d, e[[k]])
    for (i in 2:4) expect_same_fit(r[[i]], r[[1L]], paste(k, i))
    expect_identical(r[[2L]]$diagnostics$instruments, "x1:x2")
  }
})

test_that("a factor by a number equals products with dummy variables", {
  d <- inter_data()
  for (k in names(e <- inter_engines())) {
    r <- fits(list(y ~ gb + gc + gb_x1 + gc_x1 + z | x1, y ~ g * x1 + z | x1,
                   y ~ g + x1:g + z | x1, y ~ g / x1 + z | x1), d, e[[k]])
    for (i in 2:4) expect_same_fit(r[[i]], r[[1L]], paste(k, i))
    r <- fits(list(y ~ z | gb + gc + x1 + gb_x1 + gc_x1, y ~ z | g * x1,
                   y ~ z | x1 * g), d, e[[k]])
    for (i in 2:3) expect_same_fit(r[[i]], r[[1L]], paste(k, "response", i))
  }
})

test_that("the interaction of two factors equals one factor with all combinations", {
  d <- inter_data()
  for (k in names(e <- inter_engines())) {
    r <- fits(list(y ~ gh + z | x1, y ~ g * h + z | x1), d, e[[k]])
    expect_same_fit(r[[2L]], r[[1L]], k)
    r <- fits(list(y ~ z | gh, y ~ z | g * h, y ~ z | h * g), d, e[[k]])
    for (i in 2:3) expect_same_fit(r[[i]], r[[1L]], paste(k, "response", i), coefs = FALSE)
  }
})

test_that("contrasts and the origin of a covariate do not matter with main effects", {
  d <- inter_data()
  d$g2 <- d$g
  contrasts(d$g2) <- contr.sum(3)
  d$x1s <- 10 * d$x1 + 50
  for (k in names(e <- inter_engines())) {
    r <- fits(list(y ~ z | g * x1, y ~ z | g2 * x1, y ~ z | g * x1s), d, e[[k]])
    for (i in 2:3) expect_same_fit(r[[i]], r[[1L]], paste(k, i), coefs = FALSE)
    r <- fits(list(y ~ x1 * x2 + z | x1, y ~ x1s * x2 + z | x1s), d, e[[k]])
    expect_same_fit(r[[2L]], r[[1L]], paste(k, "instrument"), coefs = FALSE)
  }
})

test_that("interactions of three variables and with polynomials work", {
  d <- inter_data()
  d$sq <- d$x1^2
  for (k in names(e <- inter_engines())) {
    r <- fits(list(y ~ z | x1 * x2 * h, y ~ z | h * x2 * x1,
                   y ~ x1 * x2 * h + z | h * x2 * x1), d, e[[k]])
    for (i in 2:3) expect_same_fit(r[[i]], r[[1L]], paste(k, i))
    r <- fits(list(y ~ sq * x2 + x1:x2 + z | x1 * x2, y ~ poly(x1, 2) * x2 + z | x1 * x2),
              d, e[[k]])
    expect_same_fit(r[[2L]], r[[1L]], paste(k, "poly"))
  }
})

test_that("interactions work with weights and clusters", {
  skip_if_not_installed("survey")
  d <- inter_data()
  s <- survey::svydesign(ids = ~psu, weights = ~w, data = d)
  for (k in names(e <- inter_engines())) {
    r <- fits(list(y ~ z | x1 + x2 + x12, y ~ z | x2 * x1), s, e[[k]])
    expect_same_fit(r[[2L]], r[[1L]], k)
  }
})

test_that("the coefficient of an interaction in the response model is found", {
  # y of respondents: normal, sd 1; log odds of response 1 - 0.5 y + 0.3 x1 + 0.6 x1 h, so y
  # of nonrespondents has the mean of respondents plus 0.5
  set.seed(4)
  n <- 6000
  x1 <- rnorm(n)
  h <- rbinom(n, 1, 0.5)
  z <- rnorm(n)
  m <- 1 + 0.5 * x1 + 0.5 * h + z
  p <- 1 / (1 + exp(-(1 + 0.3 * x1 + 0.6 * x1 * h) + 0.5 * m + 0.5^2 / 2))
  r <- runif(n) < p
  y <- rnorm(n, m + 0.5 * !r)
  d <- data.frame(y = ifelse(r, y, NA), x1, h, z)
  truth <- c("(Intercept)" = 1, x1 = 0.3, h = 0, "x1:h" = 0.6, y = -0.5)
  for (e in inter_engines()) {
    f <- nmar(y ~ z | x1 * h, d, engine = e)
    b <- coef(f)
    s <- sqrt(diag(f$model$vcov))[names(b)]
    expect_setequal(names(b), names(truth))
    expect_true(all(abs(b - truth[names(b)]) < 4 * s))
    expect_lt(abs(f$y_hat - mean(y)), 4 * se(f))
    expect_gt(b[["x1:h"]] / s[["x1:h"]], 4)
  }
})

test_that("the outcome cannot be part of an interaction", {
  d <- inter_data()
  for (f in list(y ~ z | y:x1, y ~ z | y * x1, y ~ z + x1:y | x1)) {
    expect_error(nmar(f, d, engine = calib_engine()), "do not repeat it")
  }
})

test_that("combinations of factors that the data do not have", {
  d <- inter_data()
  d <- d[!(d$g == "b" & d$h == "q"), ]
  d$gh <- droplevels(d$gh)
  r <- fits(list(y ~ gh + z | x1, y ~ g * h + z | x1), d, calib_engine())
  expect_same_fit(r[[2L]], r[[1L]], "calib")
  for (e in inter_engines()[-1L]) {
    expect_error(nmar(y ~ g * h + z | x1, d, engine = e), "gb:hq")
  }
  for (e in inter_engines()) {
    expect_error(nmar(y ~ z | g * h, d, engine = e), "gb:hq")
    expect_true(nmar(y ~ z | gh, d, engine = e)$converged)
  }
})

test_that("el_engine() with interactions equals calib_engine()", {
  d <- inter_data()
  r <- fits(list(y ~ x1 * x2 + z | x1 * x2, y ~ x1 * x2 + z | x2 * x1,
                 y ~ x1 + x2 + x12 + z | x1 + x2 + x12), d, el_engine())
  a <- nmar(y ~ x1 * x2 + z | x1 * x2, d, engine = calib_engine())
  for (i in 1:3) expect_same_fit(r[[i]], a, i, tol = 1e-4)
  for (i in 1:2) expect_identical(r[[i]]$diagnostics$instruments, "z", info = paste(i))
})

test_that("exptilt_engine() and induced_logit_engine() with interactions", {
  d <- inter_data()
  for (e in list(exptilt_engine(variance_method = "none"),
                 induced_logit_engine(variance_method = "none"))) {
    r <- fits(list(y ~ x1 + x2 + x12 + z | x1 + x2 + x12, y ~ x1 * x2 + z | x1 * x2,
                   y ~ x1 * x2 + z | x2 * x1), d, e)
    for (i in 2:3) expect_equal(r[[i]]$y_hat, r[[1L]]$y_hat, tolerance = 1e-5)
  }
})

test_that("categorical_engine(): two factors in the response model equal one", {
  d <- inter_data(1500)
  d$y <- factor(ifelse(d$y > 1, "high", "low"))
  for (inter in c(FALSE, TRUE)) {
    e <- categorical_engine("logit", interactions = inter)
    r <- fits(list(y ~ z + x1 | gh, y ~ z + x1 | g * h, y ~ z + x1 | h * g), d, e)
    for (i in 2:3) expect_same_fit(r[[i]], r[[1L]], paste(inter, i), coefs = FALSE)
  }
})

test_that("lists of models can contain interactions", {
  d <- inter_data()
  v <- inter_data()[1:200, ]
  v$y <- 1 + v$x1 + v$z + rep(c(-1, 1), 100)
  a <- y ~ x1 + x2 + x12 + z
  mbc <- function(f) nmar(a, d, engine = mbc_engine(list(f), v, bootstrap_reps = 0))$y_hat
  expect_equal(mbc(~ y + x1 * x2), mbc(~ y + x1 + x2 + x12), tolerance = 1e-6)
  expect_equal(mbc(~ y + x2 * x1), mbc(~ y + x1 + x2 + x12), tolerance = 1e-6)
  mr <- function(p) nmar(a, d, engine = multirobust_engine(list(p), bootstrap_reps = 0))$y_hat
  b <- mr(model_pair(~ y + x1 + x2 + x12, ~ x1 + x2 + x12 + z))
  expect_equal(mr(model_pair(~ y + x1 * x2, ~ x1 * x2 + z)), b, tolerance = 1e-6)
  expect_equal(mr(model_pair(~ y + x2 * x1, ~ x1 * x2 + z)), b, tolerance = 1e-6)
})

test_that("predict() with a factor by number for new data with one level", {
  d <- inter_data()
  r <- fits(list(y ~ gb + gc + gb_x1 + gc_x1 + z | x1, y ~ g * x1 + z | x1), d, tilt_engine())
  new <- d[d$g == "b", ][1:4, ]
  new$g <- as.character(new$g)
  expect_equal(unname(predict(r[[2L]], new)), unname(predict(r[[1L]], new)), tolerance = 1e-5)
})

test_that("nmar_select() compares response models with interactions", {
  d <- inter_data()
  f <- nmar(y ~ x1 * x2 + z | x1, d, engine = tilt_engine())
  s <- lapply(list(~ x1 + x2 + x12, ~ x1 * x2, ~ x2 * x1), function(m) nmar_select(f, m))
  num <- function(x) unlist(Filter(is.numeric, as.list(as.data.frame(x$table))))
  expect_true(length(num(s[[1L]])) > 0)
  for (i in 2:3) expect_equal(unname(num(s[[i]])), unname(num(s[[1L]])), tolerance = 1e-6)
})
