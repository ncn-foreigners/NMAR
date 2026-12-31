# Defects found in the review of 0.4.0 (stability and edge cases).

rev_binary <- function(n = 800, seed = 3) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- as.numeric(runif(n) < plogis(0.3 + x1 + 0.5 * x2))
  r <- runif(n) < plogis(1 - 0.8 * y + 0.3 * x2)
  d <- data.frame(y = ifelse(r, y, NA), x1, x2)
  d$yl <- d$y == 1
  d$yf <- factor(ifelse(d$y == 1, "yes", "no"))
  d
}

test_that("a logical outcome gives the share of TRUE", {
  skip_on_cran() # slow
  d <- rev_binary()
  full <- d[1:100, ]
  full$y <- as.numeric(full$x1 > 0)
  full$yl <- full$y == 1
  for (e in list(method_calib(), method_selection(), method_selection(imputation = TRUE))) {
    a <- nmar(y ~ x1 + x2 | x2, d, e)
    b <- nmar(yl ~ x1 + x2 | x2, d, e)
    expect_equal(b$y_hat, a$y_hat, tolerance = 1e-10)
    expect_equal(se(b), se(a), tolerance = 1e-10)
  }
  expect_equal(nmar(y ~ x1 + x2 | x2, d, method_calib())$y_hat, 0.609272, tolerance = 1e-6)
  set.seed(1)
  a <- nmar(y ~ x1 + x2, d, method_multibc(list(~ y + x2, ~ x1 + x2), full, bootstrap_reps = 5))
  set.seed(1)
  b <- nmar(yl ~ x1 + x2, d, method_multibc(list(~ yl + x2, ~ x1 + x2), full, bootstrap_reps = 5))
  expect_equal(b$y_hat, a$y_hat, tolerance = 1e-10)
  expect_equal(se(b), se(a), tolerance = 1e-10)
})

test_that("a factor outcome is refused by the engines for numeric outcomes", {
  d <- rev_binary()
  full <- d[!is.na(d$y), ][1:100, ]
  msg <- "method_exptilt_categorical"
  expect_error(nmar(yf ~ x1 + x2 | x2, d, method_calib()), msg)
  expect_error(nmar(as.character(yf) ~ x1 + x2 | x2, d, method_calib()), msg)
  expect_error(nmar(yf ~ x1 + x2, d, method_multibc(list(~ yf + x2, ~ x1 + x2), full,
                                                bootstrap_reps = 0)), msg)
})

rev_mbc <- function(n, seed) {
  set.seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n, 2)
  g <- factor(sample(c("a", "b", "c"), n, replace = TRUE))
  y <- 1 + x1 + 0.5 * x2 + c(0, 1, -1)[g] + rnorm(n)
  data.frame(y, x1, x2, g)
}

test_that("method_multibc() builds the model matrix of `validation` as that of the data", {
  d <- rev_mbc(600, 1)
  d$y[runif(600) > plogis(1.5 - 0.5 * d$y)] <- NA
  v <- rev_mbc(150, 2)
  run <- function(v, f = y ~ x1 + x2 + g, o = NULL) {
    nmar(f, d, method_multibc(list(~ y + x2, ~ x1 + x2), v, outcome = o, bootstrap_reps = 0))$y_hat
  }
  ref <- run(v)
  v2 <- v
  v2$g <- factor(v$g, levels = c("c", "a", "b"))
  expect_equal(run(v2), ref, tolerance = 1e-10)
  v3 <- v
  v3$g <- as.character(v$g)
  expect_equal(run(v3), ref, tolerance = 1e-10)
  expect_error(run(v[v$g != "c", ]), "`validation`.*gc")
  v4 <- v
  v4$g <- factor(replace(as.character(v$g), 1:5, "new"))
  expect_error(run(v4), "`validation`.*new")
  # transformations use the centre and scale of the data
  d$x2s <- drop(scale(d$x2))
  v$x2s <- (v$x2 - mean(d$x2)) / sd(d$x2)
  expect_equal(run(v, y ~ x1 + x2, ~ x1 + scale(x2)), run(v, y ~ x1 + x2, ~ x1 + x2s),
               tolerance = 1e-10)
})

test_that("method_el() does not take the clusters of a two-stage design for strata", {
  skip_on_cran() # slow
  skip_if_not_installed("survey")
  set.seed(11)
  n <- 600
  psu <- rep(1:60, each = 10)
  u <- rnorm(60)[psu]
  x1 <- rnorm(n) + 0.5 * u
  x2 <- rnorm(n)
  y <- 1 + x1 + x2 + 0.5 * u + rnorm(n)
  y[runif(n) > plogis(1.5 - 0.5 * y)] <- NA
  d <- data.frame(y, x1, x2, psu, ssu = seq_len(n), st = rep(1:3, each = 200), w = 20)
  fit <- function(...) nmar(y ~ x1 + x2 | x2, survey::svydesign(..., weights = ~w, data = d),
                            method_el())
  one <- fit(ids = ~psu)
  two <- fit(ids = ~ psu + ssu)
  expect_equal(one$y_hat, 0.8207992, tolerance = 1e-6)
  expect_equal(two$y_hat, one$y_hat, tolerance = 1e-8)
  expect_false(any(grepl("strata", names(two$diagnostics$auxiliary_means))))
  # strata of the first stage are used, the clusters within them are not
  one <- fit(ids = ~psu, strata = ~st)
  two <- fit(ids = ~ psu + ssu, strata = ~st)
  expect_equal(two$y_hat, one$y_hat, tolerance = 1e-8)
  expect_equal(se(two), se(one), tolerance = 0.05)
  expect_equal(sum(grepl("strata", names(two$diagnostics$auxiliary_means))), 2)
})

test_that("method_exptilt_categorical() reports no standard errors at a boundary solution", {
  p <- c("Voted_A", "Voted_B", "Other", "Refusal")
  d <- data.frame(voting[rep(1:8, 4), c("Gender", "Age_group")],
                  vote = rep(c("A", "B", "Other", NA), each = 8), n = unlist(voting[p]))
  d <- d[rep(1:32, d$n), ]
  expect_warning(f <- nmar(vote ~ Age_group | Gender, d, method_exptilt_categorical()),
                 "all units of B are estimated to respond.*[Ss]tandard errors")
  expect_equal(f$y_hat, c(0.52972483, 0.41895819, 0.05131698), tolerance = 1e-6)
  expect_true(all(is.na(se(f))))
  expect_true(all(is.na(vcov(f))))
  expect_true(all(is.na(confint(f))))
  expect_true(all(is.na(summary(f)$response_vcov)))
  expect_output(print(f), "Boundary solution: response probability 1 for B")
  # they depended on the coding of the factors: between 0.018 and 0.229 for B
  d$vote <- factor(d$vote, levels = c("Other", "B", "A"))
  g <- suppressWarnings(nmar(vote ~ Age_group | Gender, d, method_exptilt_categorical()))
  o <- match(f$estimate_name, g$estimate_name)
  expect_equal(g$y_hat[o], f$y_hat, tolerance = 1e-6)
  expect_equal(se(g)[o], se(f))
  # a solution inside has them
  set.seed(4)
  n <- 3000
  x1 <- sample(4, n, TRUE)
  x2 <- sample(2, n, TRUE)
  y <- 1 + (runif(n) < plogis(-1 + 0.7 * x1 - 0.5 * (x2 == 2)))
  r <- runif(n) < plogis(1.2 - 0.8 * (y == 2) + 0.4 * (x2 == 2))
  d <- data.frame(x1 = factor(x1), x2 = factor(x2), y = factor(ifelse(r, y, NA)))
  h <- expect_no_warning(nmar(y ~ x1 | x2, d, method_exptilt_categorical()))
  expect_true(all(is.finite(se(h))) && all(is.finite(vcov(h))))
})

test_that("Heckman's model reports the mean with imputation by default", {
  # weighted mean in data from Heckman's model (n = 1000, 1000 samples): SD 0.111, mean
  # SE 0.085, coverage 91.1%; with imputation SD 0.070, mean SE 0.071, coverage 95.8%
  set.seed(5)
  n <- 1000
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  e <- rnorm(n)
  y <- 1 + x1 + e
  r <- 0.5 + 0.5 * x1 + x2 + 0.5 * e + sqrt(0.75) * rnorm(n) > 0
  d <- data.frame(y = ifelse(r, y, NA), x1, x2)
  run <- function(...) suppressWarnings(nmar(y ~ x1 | x1 + x2, d, method_selection(...)))
  def <- run("heckman")
  imp <- run("heckman", imputation = TRUE)
  wgt <- run("heckman", imputation = FALSE)
  expect_equal(def$y_hat, imp$y_hat)
  expect_equal(se(def), se(imp))
  expect_match(def$diagnostics$y_mean, "imputation")
  expect_match(wgt$diagnostics$y_mean, "weighted")
  expect_gt(abs(wgt$y_hat - imp$y_hat), 1e-4)
  # mean of the predictions x'beta
  b <- def$extra$fit$outcome$coefficients
  expect_equal(def$y_hat, mean(b[[1]] + b[[2]] * d$x1), tolerance = 1e-8)
  # the other estimators keep the weighted mean
  expect_true(method_selection("heckman")$options$imputation)
  expect_false(method_selection()$options$imputation)
  expect_false(method_selection("likelihood")$options$imputation)
  f <- nmar(y ~ x1 + x2 | x2, d, method_selection("likelihood", link = "probit"))
  expect_match(f$diagnostics$y_mean, "weighted")
})

test_that("one nonrespondent is enough for standard errors", {
  set.seed(2)
  n <- 300
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + x1 + x2 + rnorm(n)
  d <- data.frame(y = replace(y, 17, NA), x1, x2)
  # nearly complete response: close to the mean of all units and its standard error
  for (e in list(method_calib(), method_el(), method_selection())) {
    f <- expect_no_warning(nmar(y ~ x1 + x2 | x2, d, e))
    expect_equal(f$y_hat, 1.212473, tolerance = 1e-5)
    expect_equal(se(f), sd(y) / sqrt(n), tolerance = 0.01)
  }
})

test_that("the likelihood estimator does not depend on the origin of the outcome", {
  set.seed(1)
  n <- 600
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + x1 + x2 + rnorm(n)
  y[runif(n) > plogis(1.5 - 0.5 * y)] <- NA
  d <- data.frame(y, x1, x2)
  e <- method_selection("likelihood")
  a <- nmar(y ~ x1 + x2 | x2, d, e)
  expect_equal(a$y_hat, 0.8735353, tolerance = 1e-6)
  for (shift in c(200, 2020, 5000)) {             # failed from 200 on
    d$z <- d$y + shift
    b <- expect_no_warning(nmar(z ~ x1 + x2 | x2, d, e))
    expect_equal(b$y_hat - shift, a$y_hat, tolerance = 1e-6)
    expect_equal(se(b), se(a), tolerance = 1e-5)
    expect_equal(unname(coef(b)[-1]), unname(coef(a)[-1]), tolerance = 1e-5)
  }
  # another link
  p <- method_selection("likelihood", link = "probit")
  a <- nmar(y ~ x1 + x2 | x2, d, p)
  d$z <- d$y + 2020
  b <- nmar(z ~ x1 + x2 | x2, d, p)
  expect_equal(b$y_hat - 2020, a$y_hat, tolerance = 1e-6)
  expect_equal(se(b), se(a), tolerance = 1e-5)
})

rev_names <- function() {
  set.seed(1)
  n <- 600
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + x1 + x2 + rnorm(n)
  y[runif(n) > plogis(1.5 - 0.5 * y)] <- NA
  d <- data.frame(y, x1, x2, g = factor(sample(c("u", "v w"), n, TRUE)),
                  k = factor(ifelse(y > 1, "hi", "lo")), h = x2 > 0,
                  a = cut(x1, c(-Inf, -0.5, 0.5, Inf)))
  full <- data.frame(y = 1 + x1 + x2 + rnorm(n), x1, x2)[1:120, ]
  list(d = d, full = full)
}

test_that("variable names that need backticks work", {
  skip_on_cran() # slow
  s <- rev_names()
  d <- s$d
  b <- setNames(d, c("my y", "my x", "x 2", "a g", "the k", "is h", "an a"))
  same <- function(e, f, fb, eb = e) {
    set.seed(3)
    p <- suppressWarnings(nmar(f, d, e))
    set.seed(3)
    q <- suppressWarnings(nmar(fb, b, eb))
    expect_true(all(is.finite(p$y_hat)))
    expect_equal(q$y_hat, p$y_hat, tolerance = 1e-10)
    expect_equal(se(q), se(p), tolerance = 1e-10)
    expect_equal(unname(coef(q)), unname(coef(p)), tolerance = 1e-10)
    q
  }
  fb <- `my y` ~ `my x` + `x 2` | `x 2`
  q <- same(method_calib(), y ~ x1 + x2 | x2, fb)
  expect_identical(q$estimate_name, "my y")
  expect_named(coef(q), c("(Intercept)", "`my y`", "`x 2`"))
  expect_output(print(q), "Mean of my y: ")
  same(method_exptilt(), y ~ x1 + x2 | x2, fb)
  same(method_selection(imputation = TRUE), y ~ x1 + x2 | x2, fb)
  same(method_selection("likelihood"), y ~ x1 + x2 | x2, fb)
  same(method_selection("heckman"), y ~ x1 | x1 + x2, `my y` ~ `my x` | `my x` + `x 2`)
  same(method_calib(), y ~ x1 + g | x2, `my y` ~ `my x` + `a g` | `x 2`)
  same(method_exptilt_categorical(), k ~ a + h | h, `the k` ~ `an a` + `is h` | `is h`)
  fullb <- setNames(s$full, c("my y", "my x", "x 2"))
  set.seed(2)
  p <- nmar(y ~ x1 + x2, d, method_multibc(list(~ y + x2, ~ x1 + x2), s$full, bootstrap_reps = 3))
  set.seed(2)
  q <- nmar(`my y` ~ `my x` + `x 2`, b, method_multibc(list(~ `my y` + `x 2`, ~ `my x` + `x 2`),
                                                  fullb, bootstrap_reps = 3))
  expect_equal(c(q$y_hat, se(q)), c(p$y_hat, se(p)), tolerance = 1e-10)
  same(method_multirobust(model_pair(~ y + x2, ~ x1 + x2), bootstrap_reps = 3), y ~ x1 + x2,
       `my y` ~ `my x` + `x 2`,
       method_multirobust(model_pair(~ `my y` + `x 2`, ~ `my x` + `x 2`), bootstrap_reps = 3))
})

test_that("method_multibc() refuses response models that are the same or have no covariates", {
  s <- rev_names()
  run <- function(resp, ...) {
    nmar(y ~ x1 + x2, s$d, method_multibc(resp, s$full, bootstrap_reps = 0, ...))
  }
  expect_error(run(list(~ y + x2, ~ x2 + y)), "Response models 1 and 2 are the same")
  expect_error(run(list(a = ~ x1 + x2, b = ~ y + x2, c = ~ x2 + x1)),
               "\"a\" and \"c\" are the same")
  expect_error(run(list(~ y + x2, ~ 1)), "Response model 2 has no covariates")
  expect_error(run(list(~ 1)), "no covariates")
  # the same covariates with another link are another model
  f <- run(list(~ y + x2, ~ y + x2), link = c("logit", "probit"))
  expect_equal(f$y_hat, 0.9215134, tolerance = 1e-6)
  # a bootstrap sample without a solution is counted, not an error
  expect_null(NMAR:::.mbc_el(cbind(c(0.1, -0.2, 0.1), 0)))
  expect_null(NMAR:::.mbc_el(cbind(c(0.1, -0.2, 0.1), NaN)))
})

test_that("formulas may use objects that are not columns of the data", {
  s <- rev_names()
  d <- s$d
  d$x2p <- d$x2 / pi
  k0 <- pi                                        # not in the frame where the formula is made
  inside <- function(e) nmar(y ~ x1 + I(x2 / k0) | I(x2 / k0), d, e)
  for (e in list(method_calib(), method_exptilt(), method_selection("likelihood"))) {
    a <- nmar(y ~ x1 + x2p | x2p, d, e)
    b <- nmar(y ~ x1 + I(x2 / pi) | I(x2 / pi), d, e)
    expect_equal(c(b$y_hat, se(b)), c(a$y_hat, se(a)), tolerance = 1e-8)
    expect_equal(inside(e)$y_hat, a$y_hat, tolerance = 1e-8)
  }
  full <- s$full
  mbc <- function(m) nmar(y ~ x1 + x2, d, method_multibc(m, full, bootstrap_reps = 0))$y_hat
  expect_equal(mbc(list(~ y + I(x2 / pi), ~ x1 + x2)), mbc(list(~ y + x2, ~ x1 + x2)),
               tolerance = 1e-8)
  mr <- function(m) nmar(y ~ x1 + x2, d, method_multirobust(m, bootstrap_reps = 0))$y_hat
  expect_equal(mr(model_pair(~ y + I(x2 / k0), ~ x1 + x2)), mr(model_pair(~ y + x2, ~ x1 + x2)),
               tolerance = 1e-8)
  # a name that is neither a column nor data is still reported, also if a function has it
  expect_error(nmar(y ~ x1 | zz, d, method_calib()), "not found in `data`: zz")
  expect_error(nmar(y ~ x1 + t | t, d, method_calib()), "not found in `data`: t")
  expect_error(mbc(list(~ y + zz, ~ x1 + x2)), "not found in `data`: zz")
})

test_that("the outcome can be a long expression", {
  s <- rev_names()
  d <- s$d
  d$a_long_name_of_the_outcome <- d$y
  d$another_long_name_of_a_shift <- 0
  d$yy <- d$y / 2
  f <- I((a_long_name_of_the_outcome + another_long_name_of_a_shift + 0) / (1 + 1)) ~ x1 + x2 | x2
  expect_gt(nchar(paste(deparse(f[[2]]), collapse = "")), 70)
  for (e in list(method_calib(), method_exptilt(), method_selection("likelihood"),
                 method_selection(imputation = TRUE))) {
    a <- nmar(yy ~ x1 + x2 | x2, d, e)
    b <- nmar(f, d, e)
    expect_equal(c(b$y_hat, se(b)), c(a$y_hat, se(a)), tolerance = 1e-8)
  }
  g <- I((a_long_name_of_the_outcome + another_long_name_of_a_shift + 0) / (1 + 1)) ~ x1 + x2
  m <- list(~ I((a_long_name_of_the_outcome + another_long_name_of_a_shift + 0) / (1 + 1)) + x2)
  full <- s$full
  full$a_long_name_of_the_outcome <- full$yy <- full$y
  full$yy <- full$y / 2
  full$another_long_name_of_a_shift <- 0
  a <- nmar(yy ~ x1 + x2, d, method_multibc(list(~ yy + x2), full, bootstrap_reps = 0))
  b <- nmar(g, d, method_multibc(m, full, bootstrap_reps = 0))
  expect_equal(b$y_hat, a$y_hat, tolerance = 1e-8)
})

test_that("infinite values are reported by name", {
  s <- rev_names()
  d <- s$d
  resp <- which(!is.na(d$y))[3]
  bad <- function(v, i = resp) {
    d[[v]][i] <- Inf
    d
  }
  engines <- list(method_calib(), method_exptilt(), method_exptilt("riddles"), method_selection(),
                  method_selection("likelihood"), method_el())
  for (e in engines) {
    expect_error(nmar(y ~ x1 + x2 | x2, bad("y"), e), "Infinite values in: y")
    expect_error(nmar(y ~ x1 + x2 | x2, bad("x1"), e), "Infinite values in: x1")
    expect_error(nmar(y ~ x1 + x2 | x2, bad("x2"), e), "Infinite values in: x2")
    expect_error(nmar(y ~ x1 + x2 | x2, bad("x1", which(is.na(d$y))[2]), e),
                 "Infinite values in: x1")
  }
  expect_error(nmar(y ~ x1 | x1 + x2, bad("x2"), method_selection("heckman")),
               "Infinite values in: x2")
  expect_error(nmar(k ~ x1 + h | h, bad("x1"), method_exptilt_categorical()), "Infinite values in: x1")
  mbc <- function(d, v = s$full) {
    nmar(y ~ x1 + x2, d, method_multibc(list(~ y + x2, ~ x1 + x2), v, bootstrap_reps = 0))
  }
  mr <- function(d) {
    nmar(y ~ x1, d, method_multirobust(model_pair(~ y + x2, ~ x1 + x2), bootstrap_reps = 0))
  }
  for (v in c("y", "x1", "x2")) {
    expect_error(mbc(bad(v)), paste("Infinite values in:", v))
    expect_error(mr(bad(v)), paste("Infinite values in:", v))
  }
  full <- s$full
  full$x1[2] <- -Inf
  expect_error(mbc(d, full), "Infinite values in `validation`: x1")
  full <- s$full
  full$y[2] <- Inf
  expect_error(mbc(d, full), "Infinite values in `validation`: y")
})

test_that("a factor with one category among respondents is reported", {
  s <- rev_names()
  d <- s$d
  d$g2 <- factor(ifelse(is.na(d$y) & seq_len(600) %% 3 == 0, "b", "a"))
  d$c2 <- as.character(d$g2)
  msg <- "has one category among respondents"
  for (e in list(method_calib(), method_exptilt(), method_selection(),
                 method_selection("likelihood"))) {
    expect_error(nmar(y ~ x1 + x2 | g2, d, e), paste("g2", msg))
    expect_error(nmar(y ~ x1 + x2 | c2, d, e), paste("c2", msg))
  }
  expect_error(nmar(k ~ a + x2 | g2, d, method_exptilt_categorical()), paste("g2", msg))
  expect_error(nmar(y ~ x1 | x1 + g2, d, method_selection("heckman")), paste("g2", msg))
})

test_that("two-phase designs are refused with a clear message", {
  skip_if_not_installed("survey")
  d <- rev_names()$d
  d$id <- seq_len(nrow(d))
  d$second <- rep(c(TRUE, TRUE, FALSE), 200)
  for (m in c("full", "simple")) {
    tp <- survey::twophase(id = list(~id, ~id), subset = ~second, data = d, method = m)
    for (e in list(method_calib(), method_exptilt(), method_el(),
                   method_induced_logit())) {
      expect_error(nmar(y ~ x1 + x2 | x2, tp, e), "Two-phase designs are not supported")
    }
  }
})

test_that("a factor level that the data do not have, as left by subset(), does no harm", {
  skip_on_cran() # slow
  s <- rev_names()
  d <- s$d
  d$gd <- factor(ifelse(d$x1 > 0, "a", "b"))
  d$gu <- factor(d$gd, levels = c("a", "b", "none"))
  same <- function(e, f, fu) {
    set.seed(4)
    a <- suppressWarnings(nmar(f, d, e))
    set.seed(4)
    b <- suppressWarnings(nmar(fu, d, e))
    expect_true(all(is.finite(a$y_hat)))
    expect_equal(c(b$y_hat, se(b)), c(a$y_hat, se(a)), tolerance = 1e-10)
    expect_identical(names(coef(b)), sub("gd", "gu", names(coef(a))))
  }
  for (e in list(method_calib(), method_exptilt(), method_exptilt("riddles"), method_selection(),
                 method_selection("likelihood"))) {
    same(e, y ~ x1 + x2 | gd, y ~ x1 + x2 | gu)   # in the response model
    same(e, y ~ x2 + gd | x2, y ~ x2 + gu | x2)   # instrument
  }
  same(method_exptilt_categorical(), k ~ a + gd | gd, k ~ a + gu | gu)
  same(method_selection("heckman"), y ~ x1 + gd | x1 + x2 + gd, y ~ x1 + gu | x1 + x2 + gu)
  full <- s$full
  full$gd <- factor(ifelse(full$x1 > 0, "a", "b"))
  full$gu <- factor(full$gd, levels = c("none", "a", "b"))
  a <- nmar(y ~ x1 + x2 + gd, d, method_multibc(list(~ y + gd, ~ x1 + x2), full, bootstrap_reps = 0))
  b <- nmar(y ~ x1 + x2 + gu, d, method_multibc(list(~ y + gu, ~ x1 + x2), full, bootstrap_reps = 0))
  expect_equal(b$y_hat, a$y_hat, tolerance = 1e-10)
  mr <- function(g) {
    f <- as.formula(paste("~ y +", g))
    o <- as.formula(paste("~ x1 + x2 +", g))
    nmar(as.formula(paste("y ~ x1 + x2 +", g)), d,
         method_multirobust(model_pair(f, o), bootstrap_reps = 0))$y_hat
  }
  expect_equal(mr("gu"), mr("gd"), tolerance = 1e-10)
})

test_that("the multinomial logit model does not depend on the origin of the covariates", {
  skip_on_cran() # slow
  set.seed(11)
  n <- 600
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + x1 + x2 + rnorm(n)
  y[runif(n) > plogis(1.5 - 0.5 * y + 0.3 * x2)] <- NA
  d <- data.frame(x1, x2, k = cut(y, quantile(y, 0:3 / 3, na.rm = TRUE), c("a", "b", "c"),
                                  include.lowest = TRUE))
  e <- method_exptilt_categorical("logit")
  a <- nmar(k ~ x1 + x2 | x2, d, e)
  expect_equal(a$y_hat, c(0.307455, 0.246051, 0.446494), tolerance = 1e-5)
  for (s in list(c(1000, 1000), c(2000, 2020), c(1e4, -1e4))) {   # "separation" before
    d$z1 <- d$x1 + s[1]
    d$z2 <- d$x2 + s[2]
    b <- expect_no_warning(nmar(k ~ z1 + z2 | z2, d, e))
    expect_equal(b$y_hat, a$y_hat, tolerance = 1e-6)
    expect_equal(se(b), se(a), tolerance = 1e-5)
  }
})
