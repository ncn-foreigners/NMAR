# Survey design objects, estimated totals, replicate weights

quiet <- function(e) suppressWarnings(suppressMessages(e))

design_data <- function(seed = 1, m = 60, k = 10, w = NULL) {
  set.seed(seed)
  n <- m * k
  d <- data.frame(cl = rep(seq_len(m), each = k), st = rep(1:3, each = n / 3),
                  id = seq_len(n), age = runif(n, 25, 64), hh = 1 + rpois(n, 1.5))
  d$w <- if (is.null(w)) rep(runif(m, 5, 30), each = k) else w
  d$y <- 7 + 0.03 * d$age - 0.1 * d$hh + rep(rnorm(m, 0, 0.1), each = k) +
    rnorm(n, 0, 0.4)
  d$yfull <- d$y
  d$y[runif(n) > plogis(6.3 - 0.8 * d$y + 0.1 * d$hh)] <- NA
  d$b <- as.numeric(d$y > 8)
  d
}
tot <- function(d, w = d$w) colSums(model.matrix(~ age + hh, d) * w)
fit <- function(...) quiet(ps_nmar(y ~ age + hh, ~ hh, ..., imputation = "mean"))

test_that("svydesign gives the results of strata, cluster and weights", {
  skip_on_cran() # slow
  skip_if_not_installed("survey")
  d <- design_data()
  D <- survey::svydesign(ids = ~cl, strata = ~st, weights = ~w, data = d, nest = TRUE)
  for (m in c("calibration", "chang_kott")) {
    f1 <- fit(d, tot(d), weights = "w", strata = "st", cluster = "cl", method = m)
    f2 <- fit(D, tot(d), method = m)
    f3 <- fit(design = D, pop_totals = tot(d), method = m)
    expect_equal(f1$se, f2$se, tolerance = 1e-10)
    expect_equal(f1$vcov, f2$vcov, tolerance = 1e-10)
    expect_equal(f2$se, f3$se)
    expect_equal(confint(f1), confint(f2))
    expect_equal(nmar_bias(f1)$estimates, nmar_bias(f2)$estimates, tolerance = 1e-10)
    expect_equal(nmar_diagnostics(f1)$first_stage, nmar_diagnostics(f2)$first_stage,
                 tolerance = 1e-10)
  }
  expect_equal(f2$design$df, 57)
  expect_equal(nmar_weak_ci(f1)$mean, nmar_weak_ci(f2)$mean, tolerance = 1e-8)
  expect_equal(quiet(nmar_select(f1, data = d))$table, quiet(nmar_select(f2))$table,
               tolerance = 1e-5)
})

test_that("intervals use t quantiles with a design", {
  skip_if_not_installed("survey")
  d <- design_data()
  D <- survey::svydesign(ids = ~cl, strata = ~st, weights = ~w, data = d, nest = TRUE)
  f <- fit(D, tot(d))
  ci <- confint(f, "means")["Y1", ]
  expect_equal(unname(diff(ci)), 2 * qt(0.975, 57) * f$se[["Y1_sandwich"]])
})

test_that("replicate designs give the jackknife of the contributions", {
  skip_if_not_installed("survey")
  d <- design_data()
  D <- survey::svydesign(ids = ~cl, strata = ~st, weights = ~w, data = d, nest = TRUE)
  J <- survey::as.svrepdesign(D, type = "JKn")
  a <- fit(D, tot(d))
  b <- fit(J, tot(d))
  expect_equal(a$se[1:3], b$se[1:3], tolerance = 1e-10)
  expect_null(b$design$miss)
  # the operator is that of the survey package
  q <- cbind(d$age, d$hh) * d$w
  for (X in list(J, survey::as.svrepdesign(D, type = "subbootstrap", replicates = 50))) {
    v <- NMAR:::.read_design(X)$des$var(q)
    expect_equal(v, unname(as.matrix(vcov(survey::svytotal(~ age + hh, X)))),
                 tolerance = 1e-10, ignore_attr = TRUE)
  }
})

test_that("variance operator: fpc, stages, domains, pps", {
  skip_if_not_installed("survey")
  d <- design_data(w = 12)
  d$N1 <- 80
  d$N2 <- 30
  brute <- function(D, i = c(1, 7, 300)) {
    s <- NMAR:::.read_design(D)
    n <- nrow(s$data)
    list(got = if (is.null(s$des$miss)) rep(0, length(i)) else s$des$miss[i],
         want = vapply(i, function(j)
           1 - s$des$var(replace(numeric(n), j, 1))[1L], 0))
  }
  D2 <- survey::svydesign(ids = ~ cl + id, strata = ~st, fpc = ~ N1 + N2, data = d)
  D1 <- survey::svydesign(ids = ~cl, strata = ~st, fpc = ~N1, weights = ~w, data = d,
                          nest = TRUE)
  d$pi <- runif(nrow(d), 0.05, 0.3)
  Db <- survey::svydesign(ids = ~1, fpc = ~pi, pps = "brewer", data = d)
  n <- nrow(d)
  P2 <- outer(rep(0.3, n), rep(0.3, n)) * (n - 1) / (n - 0.3)
  diag(P2) <- 0.3
  d$p3 <- 0.3
  Dy <- survey::svydesign(ids = ~1, probs = ~p3, data = d, pps = survey::ppsmat(P2),
                          variance = "YG")
  P3 <- outer(d$pi, d$pi)
  diag(P3) <- d$pi
  Dh <- survey::svydesign(ids = ~1, probs = ~pi, data = d, pps = survey::ppsmat(P3))
  for (D in list(D2, D1, Dy, Dh)) {
    r <- brute(D)
    expect_equal(r$got, r$want, tolerance = 1e-8)
  }
  r <- brute(Db)                                 # Brewer: n / (n - 1) factor
  expect_equal(r$got, r$want, tolerance = 0.02)
  # total of weighted contributions
  q <- cbind(d$age, d$hh)
  v <- NMAR:::.read_design(D2)$des$var(q / D2$prob)
  expect_equal(v, unname(as.matrix(vcov(survey::svytotal(~ age + hh, D2)))),
               ignore_attr = TRUE)
  # domain
  S <- subset(D1, hh > 1)
  s <- NMAR:::.read_design(S)
  v <- s$des$var(s$data$age * s$w)
  expect_equal(v[1L], as.numeric(vcov(survey::svytotal(~age, S))))
})

test_that("simple random sampling with fpc agrees with the internal formula", {
  skip_if_not_installed("survey")
  d <- design_data(w = 1 / 0.3)
  d$N <- nrow(d) / 0.3
  D <- survey::svydesign(ids = ~1, fpc = ~N, data = d)
  a <- fit(D, tot(d))
  b <- fit(d, tot(d), weights = "w")
  expect_equal(a$se[1:3], b$se[1:3], tolerance = 0.01)
  no <- a
  no$design$miss <- NULL
  v <- NMAR:::.sandwich(unname(a$xi), a$d, a$nr, no$design)$var
  expect_lt(sqrt(v[["Y1"]]), 0.95 * a$se[["Y1_sandwich"]])
  # Poisson sampling: identical estimators
  d$pi <- runif(nrow(d), 0.1, 0.5)
  P <- outer(d$pi, d$pi)
  diag(P) <- d$pi
  H <- survey::svydesign(ids = ~1, probs = ~pi, data = d, pps = survey::ppsmat(P))
  d$w <- 1 / d$pi
  expect_equal(fit(H, tot(d))$se[1:3],
               fit(d, tot(d), weights = "w", sampling = "poisson")$se[1:3],
               tolerance = 0.01)
})

test_that("unsupported designs and conflicting arguments are refused", {
  skip_if_not_installed("survey")
  d <- design_data()
  D <- survey::svydesign(ids = ~cl, weights = ~w, data = d)
  expect_error(ps_nmar(y ~ age + hh, ~ hh, d, tot(d), design = D), "do not give `data`")
  expect_error(ps_nmar(y ~ age + hh, ~ hh, D, tot(d), design = D), "as `data` or")
  expect_error(ps_nmar(y ~ age + hh, ~ hh, D, tot(d), weights = "w"), "come from the design")
  expect_error(ps_nmar(y ~ age + hh, ~ hh, D, tot(d), sampling = "wr"), "wr")
  expect_error(ps_nmar(y ~ age + hh, ~ hh, pop_totals = tot(d)), "`data` or `design`")
  expect_error(ps_nmar(y ~ age + hh, ~ hh, design = d, pop_totals = tot(d)),
               "design object")
  d$s <- d$id %% 2 == 0
  T2 <- survey::twophase(id = list(~cl, ~id), subset = ~s, data = d)
  expect_error(fit(T2, tot(d)), "Two-phase")
})

test_that("totals of the sample: point estimates, two equivalent formulas", {
  skip_if_not_installed("survey")
  d <- design_data(m = 1200, k = 1, w = 8)
  D <- survey::svydesign(ids = ~1, weights = ~w, data = d)
  for (m in c("calibration", "chang_kott", "el")) {
    k <- fit(d, tot(d), weights = "w", method = m)
    a <- fit(d, "sample", weights = "w", sampling = "wr", method = m)
    b <- fit(D, "sample", method = m)
    expect_equal(k$estimates, a$estimates, tolerance = 1e-8)
    expect_equal(unname(a$totals_from), rep("sample", 3L))
    # analytic two-phase formula against the variance of the contributions
    expect_equal(a$se[1:3], b$se[1:3], tolerance = 0.02)
    expect_false(isTRUE(all.equal(k$se[1:3], a$se[1:3], tolerance = 0.02)))
  }
  # without covariates of the nonrespondents the analytic formula still applies
  d2 <- d
  d2$age[is.na(d$y)] <- NA
  a <- fit(d, "sample", weights = "w", method = "chang_kott")
  b <- fit(d2, nmar_totals(tot(d), from = "sample"), weights = "w", method = "chang_kott")
  expect_equal(a$se[["Y1_sandwich"]], b$se[["Y1_sandwich"]], tolerance = 0.02)
  D2 <- survey::svydesign(ids = ~1, weights = ~w, data = d2)
  expect_error(fit(D2, nmar_totals(tot(d), from = "sample")), "covariates of all")
})

test_that("with full response, totals of the sample give the design variance", {
  skip_if_not_installed("survey")
  # response probability close to one: Y1 is almost the weighted mean
  d <- design_data(3)
  d$y <- d$yfull
  set.seed(4)
  d$y[runif(nrow(d)) > plogis(9.5 - 0.8 * d$y)] <- NA
  expect_gt(sum(is.na(d$y)), 1)
  D <- survey::svydesign(ids = ~cl, strata = ~st, weights = ~w, data = d, nest = TRUE)
  f <- fit(D, "sample", method = "chang_kott")
  s <- survey::SE(survey::svymean(~yfull, D))
  expect_equal(f$se[["Y1_sandwich"]], as.numeric(s), tolerance = 0.05)
})

test_that("sampling = 'wr' is chosen without weights, and known totals remain finite", {
  d <- design_data(w = 1)
  expect_message(a <- ps_nmar(y ~ age + hh, ~ hh, d, "sample", imputation = "mean"),
                 "much larger population")
  b <- fit(d, tot(d))
  expect_equal(a$sampling, "wr")
  expect_equal(a$estimates, b$estimates, tolerance = 1e-8)
  # variance = response phase + variance of the sample mean
  r <- !is.na(d$y)
  s2 <- a$se[["Y1_sandwich"]]^2 - b$se[["Y1_sandwich"]]^2
  p <- a$p_obs
  y <- d$y[r]
  v <- sum((y - a$estimates[["Y1"]])^2 / p) / nrow(d)^2
  expect_equal(s2, v, tolerance = 0.02)
})

test_that("external totals: all input forms, and the delta method", {
  skip_if_not_installed("survey")
  d <- design_data()
  set.seed(9)
  e <- data.frame(age = runif(500, 25, 64), hh = 1 + rpois(500, 1.5),
                  w = sum(d$w) / 500 * runif(500, 0.8, 1.2), p = rep(1:50, each = 10))
  D <- survey::svydesign(ids = ~cl, strata = ~st, weights = ~w, data = d, nest = TRUE)
  E <- survey::svydesign(ids = ~p, weights = ~w, data = e)
  M <- model.matrix(~ age + hh, e)
  To <- colSums(M * e$w)
  Vt <- unname(as.matrix(vcov(survey::svytotal(M, E))))
  for (m in c("calibration", "chang_kott", "el")) {
    a <- fit(D, E, method = m)
    b <- fit(D, nmar_totals(To, Vt), method = m)
    k <- fit(D, To, method = m)
    expect_equal(a$estimates, k$estimates, tolerance = 1e-8)
    expect_equal(a$se, b$se, tolerance = 1e-8)
    # numerical derivative of the estimates with respect to the totals
    J <- sapply(1:3, function(j) {
      h <- 1e-4 * To[j]
      z <- function(s) fit(D, replace(To, j, To[j] + s * h), method = m,
                           control = ps_control(tol = 1e-12))$estimates[1:3]
      (z(1) - z(-1)) / (2 * h)
    })
    expect_equal(unname(a$se[1:3]^2 - k$se[1:3]^2), unname(diag(J %*% Vt %*% t(J))),
                 tolerance = 1e-3)
  }
  s <- fit(D, list(c("(Intercept)" = sum(d$w)), survey::svytotal(~ age + hh, E)))
  expect_equal(unname(s$totals_from), c("known", "external", "external"))
  mix <- fit(D, list(c("(Intercept)" = sum(d$w)), "sample"))
  expect_equal(unname(mix$totals_from[["(Intercept)"]]), "known")
  expect_equal(sum(mix$totals_from == "sample"), 2)
  expect_output(print(summary(s)), "from another survey")
})

test_that("nmar_totals checks its input", {
  expect_error(nmar_totals(1:2), "named")
  expect_error(nmar_totals(c(a = 1), from = "external"), "vcov")
  expect_error(nmar_totals(c(a = 1), 1, from = "sample"), "vcov")
  expect_error(nmar_totals(c(a = 1, b = 2), diag(3)), "match")
  expect_equal(nmar_totals(c(a = 1, b = 2), c(3, 4))$vcov, diag(3:4),
               ignore_attr = TRUE)
  expect_error(ps_nmar(y ~ age + hh, ~ hh, design_data(), pop_totals = "smaple"), "`totals` must be a named vector")
})

test_that("a factor in the external survey may lack a level", {
  skip_if_not_installed("survey")
  d <- design_data()
  d$g <- factor(sample(letters[1:3], nrow(d), TRUE))
  e <- data.frame(age = runif(200, 25, 64), hh = 1 + rpois(200, 1.5), g = "b", w = 40)
  E <- survey::svydesign(ids = ~1, weights = ~w, data = e)
  x <- NMAR:::.ext_totals(E, list(terms(~ age + g), terms(~hh)), list(g = letters[1:3]))
  expect_equal(names(x$total), c("(Intercept)", "age", "gb", "gc", "hh"))
  expect_equal(x$total[["gc"]], 0)
})

test_that("replicate estimates agree with the linearisation", {
  skip_on_cran() # slow
  skip_if_not_installed("survey")
  d <- design_data(2)
  D <- survey::svydesign(ids = ~cl, strata = ~st, weights = ~w, data = d, nest = TRUE)
  for (z in list(tot(d), "sample")) for (m in c("calibration", "chang_kott")) {
    f <- fit(D, z, method = m)
    r <- nmar_replicate(f, seed = 1)
    o <- nmar_replicate(f, refit = FALSE, seed = 1)
    expect_equal(unname(r$se[c("Y1", "Y2", "Y3")]), unname(f$se[1:3]), tolerance = 0.05)
    expect_equal(unname(o$se[c("Y1", "Y2", "Y3")]), unname(f$se[1:3]), tolerance = 0.05)
    expect_equal(r$n_onestep, 0)
    s <- survey::svymean(~y, r$design)
    expect_equal(as.numeric(coef(s)), f$estimates[["Y1"]], tolerance = 1e-6)
    expect_equal(as.numeric(survey::SE(s)), r$se[["Y1"]], tolerance = 1e-3)
  }
  # parameters: to first order the variance of xi is the sandwich
  expect_equal(unname(o$se[names(f$xi)]), unname(sqrt(diag(f$vcov))), tolerance = 0.05)
  expect_output(print(r), "Replicate SE")
  # respondents' route, mean-score equations
  g <- quiet(ps_nmar(b ~ age + hh, ~ hh, D, model = "respondents", method = "mip",
                     family = binomial(), imputation = "mean"))
  r <- nmar_replicate(g, refit = FALSE, seed = 1)
  expect_equal(r$se[["Y2"]], g$se[["Y2_sandwich"]], tolerance = 0.1)
})

test_that("replicates: external totals follow the covariance matrix exactly", {
  skip_if_not_installed("survey")
  d <- design_data(2)
  D <- survey::svydesign(ids = ~cl, strata = ~st, weights = ~w, data = d, nest = TRUE)
  To <- tot(d)
  V <- diag(c(0, (0.02 * To[2:3])^2))
  f <- fit(D, nmar_totals(To, V), method = "chang_kott")
  r <- nmar_replicate(f, seed = 3)
  w <- weights(r$design, "analysis")
  X <- model.matrix(~ age + hh, d)[!is.na(d$y), ]
  dT <- crossprod(w, X) - rep(To, each = ncol(w))
  expect_equal(unname(r$scale * crossprod(dT * r$rscales, dT)), V, tolerance = 1e-6)
  expect_equal(r$se[["Y1"]], f$se[["Y1_sandwich"]], tolerance = 0.1)
})

test_that("response phase in replicates with fpc", {
  skip_on_cran() # slow
  skip_if_not_installed("survey")
  d <- design_data(2, m = 90)
  d$N1 <- 40
  D <- survey::svydesign(ids = ~cl, strata = ~st, fpc = ~N1, data = d, nest = TRUE)
  f <- fit(D, tot(d, weights(D)), method = "chang_kott")
  a <- nmar_replicate(f, type = "JKn", seed = 1)
  b <- nmar_replicate(f, type = "JKn", seed = 1, response_phase = FALSE)
  expect_true(a$response_phase)
  expect_equal(a$se[["Y1"]], f$se[["Y1_sandwich"]], tolerance = 0.08)
  expect_lt(b$se[["Y1"]], 0.8 * f$se[["Y1_sandwich"]])
})

test_that("nmar_replicate without a design object, and its refusals", {
  skip_if_not_installed("survey")
  d <- design_data(2)
  f <- fit(d, tot(d), weights = "w", strata = "st", cluster = "cl", method = "chang_kott")
  r <- nmar_replicate(f, data = d, refit = FALSE)
  expect_equal(r$se[["Y1"]], f$se[["Y1_sandwich"]], tolerance = 0.05)
  g <- fit(transform(d, w = 1), tot(d, 1), sampling = "fixed")
  expect_error(nmar_replicate(g, data = d), "the sample is the population")
  D <- survey::svydesign(ids = ~cl, weights = ~w, data = d)
  J <- survey::as.svrepdesign(D)
  f <- fit(D, tot(d))
  expect_error(nmar_replicate(f, survey::as.svrepdesign(D[1:100, ])), "rows and weights")
  expect_error(nmar_replicate(f, D), "replicate design")
  J$repweights <- -as.matrix(weights(J, "analysis"))
  J$combined.weights <- TRUE
  expect_error(nmar_replicate(f, J), "Negative")
})

test_that("designs of svrep", {
  skip_on_cran() # slow
  skip_if_not_installed("svrep")
  skip_if_not_installed("survey")
  d <- design_data(w = 12)
  d$N1 <- 80
  d$N2 <- 30
  D <- survey::svydesign(ids = ~ cl + id, strata = ~st, fpc = ~ N1 + N2, data = d)
  Tw <- tot(d, weights(D))
  G <- quiet(svrep::as_fays_gen_rep_design(D, "Stratified Multistage SRS",
                                           max_replicates = Inf))
  a <- fit(D, Tw)
  b <- fit(G, Tw)
  expect_equal(a$se[1:3], b$se[1:3], tolerance = 1e-6)
  expect_equal(a$design$miss, b$design$miss, tolerance = 1e-6)
  # totals calibrated by svrep and by nmar_replicate have the same variance
  r <- quiet(nmar_replicate(b, seed = 1))
  s <- svrep::summarize_rep_weights(r$design, type = "overall")
  expect_equal(s$avg_wgt_sum, Tw[["(Intercept)"]], tolerance = 1e-6)
})

test_that("multistage corrections: default replicates and malformed designs", {
  skip_on_cran() # slow
  skip_if_not_installed("survey")
  d <- design_data(2, m = 60, k = 10)
  d$N1 <- 50
  d$N2 <- 20
  D <- survey::svydesign(ids = ~ cl + id, strata = ~st, fpc = ~ N1 + N2, data = d)
  f <- fit(D, tot(d, weights(D)), method = "chang_kott")
  r <- nmar_replicate(f, refit = FALSE, B = 400, seed = 1)
  expect_match(r$label, "mrbbootstrap")
  expect_true(r$response_phase)
  expect_equal(r$se[["Y1"]], f$se[["Y1_sandwich"]], tolerance = 0.2)
  J <- survey::as.svrepdesign(D, type = "mrbbootstrap", replicates = 20)
  J$scale <- NULL
  expect_error(fit(J, tot(d, weights(D))), "valid `scale`")
})
