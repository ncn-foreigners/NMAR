test_that("moment ratios equal the direct formulas and do not overflow", {
  ratio <- NMAR:::il_m2_over_m1_ratio_weighted
  logm <- NMAR:::il_log_m1_hat_weighted
  e <- c(-1, 0.5, 2)
  expect_equal(ratio(e, 0.7), sum(e * exp(0.7 * e)) / sum(exp(0.7 * e)))
  expect_equal(logm(e, 0.7), log(mean(exp(0.7 * e))))
  expect_equal(ratio(e, 0), mean(e))
# exp(2000) is not finite; the largest residual dominates
  expect_equal(ratio(e, 1000), 2)
  expect_equal(logm(e, 1000), 2000 - log(3))
  for (f in list(ratio, logm)) {
    expect_error(f(e, NA), "gamma")
    expect_error(f(e, c(1, 2)), "gamma")
    expect_error(f(numeric(0), 1), "length")
    expect_error(f(c(1, Inf), 1), "finite")
    expect_error(f(e, 1, 1:2), "same length")
    expect_error(f(e, 1, c(1, 1, -1)), "nonnegative")
    expect_error(f(e, 1, c(0, 0, 0)), "positive")
  }
})

test_that("engines have a name and a short print", {
  engines <- list(empirical_likelihood = el_engine(start = list(beta = 1, W = 0.5, lambda = 0)),
                  exponential_tilting = exptilt_engine(),
                  exponential_tilting_nonparam = exptilt_nonparam_engine(refusal_col = "r"),
                  induced_logistic = induced_logit_engine())
  labels <- c("Empirical Likelihood", "Exponential Tilting (ET)", "(nonparametric)", "Induced Logistic")
  for (i in seq_along(engines)) {
    expect_equal(engine_name(engines[[i]]), names(engines)[i])
    expect_output(print(engines[[i]]), labels[i], fixed = TRUE)
  }
  expect_output(print(engines[[1]]), "start: beta, W, lambda")
  expect_equal(engine_name(structure(list(), class = "nmar_engine")), "nmar_engine")
  fmt <- NMAR:::s3_fmt_val
  expect_equal(vapply(list(NULL, NaN, -Inf, TRUE, mean, 1:3, list(1, 2), list(name = "logit")), fmt, ""),
               c("<NULL>", "NaN", "-Inf", "TRUE", "<fn>", "[3]", "<list:2>", "logit"))
})

test_that("invalid numeric options fall back to the defaults", {
  old <- options(nmar.eta_cap = -1, nmar.grad_eps = "a", nmar.grad_d = NA, nmar.el_denom_floor = 0)
  on.exit(options(old))
  expect_equal(NMAR:::nmar_get_numeric_settings(), list(eta_cap = 50, grad_eps = 1e-6, grad_d = 1e-3))
  expect_equal(NMAR:::nmar_get_el_denom_floor(), 1e-8)
})

test_that("solver control keeps valid entries and warns about the others", {
  clean <- NMAR:::sanitize_nleqslv_control
  expect_equal(clean(NULL), list())
  expect_equal(clean(list(xtol = 1e-9, maxit = 20, global = "none")), list(xtol = 1e-9, maxit = 20))
  expect_warning(expect_equal(clean(list(foo = 1)), list(), ignore_attr = TRUE), "foo")
  expect_warning(expect_null(clean(list(ftol = -1))$ftol), "ftol")
  expect_warning(expect_null(clean(list(maxit = 0))$maxit), "maxit")
  expect_warning(expect_null(clean(list(trace = "yes"))$trace), "trace")
  top <- NMAR:::validate_nleqslv_top
  expect_equal(top(list(global = "hook", xscalm = "fixed")), list(global = "hook", xscalm = "fixed"))
  expect_warning(expect_equal(top(list(global = "x"))$global, "qline"), "global")
  expect_warning(expect_equal(top(list(xscalm = "x"))$xscalm, "auto"), "xscalm")
  expect_equal(NMAR:::merge_nleqslv_top(list(global = "none"), list(global = "hook", xscalm = "auto")),
               list(global = "none", xscalm = "auto"))
})

test_that("weighted cross products equal the matrix formulas, also for negative weights", {
  X <- cbind(1, c(1, 4, 2))
  y <- c(2, 0, 1)
  for (w in list(c(1, 2, 3), c(1, -2, 3))) {
    expect_equal(NMAR:::shared_weighted_gram(X, w), t(X) %*% diag(w) %*% X)
    expect_equal(c(NMAR:::shared_weighted_Xty(X, w, y)), c(t(X) %*% (w * y)))
  }
  expect_error(NMAR:::shared_weighted_gram(X, 1:2), "nrow")
  expect_error(NMAR:::shared_weighted_Xty(X, 1:2, y), "length")
})

test_that("scores of the response families are derivatives of the log-likelihood", {
  eta <- c(-2, 0.3, 1.5)
  h <- 1e-6
  for (fam in list(NMAR:::logit_family(), NMAR:::probit_family())) {
    for (delta in list(1, 0, 0.4)) {
      ll <- function(e) delta * log(fam$linkinv(e)) + (1 - delta) * log(1 - fam$linkinv(e))
      num <- (ll(eta + h) - ll(eta - h)) / (2 * h)
      expect_equal(fam$score_eta(eta, rep(delta, 3)), num, tolerance = 1e-6)
    }
    expect_equal(fam$score_eta(eta), fam$score_eta(eta, rep(1, 3)))
    expect_error(fam$score_eta(eta, rep(2, 3)), "\\[0, 1\\]")
    expect_error(fam$score_eta(eta, c(1, NA, 1)), "finite")
  }
})
