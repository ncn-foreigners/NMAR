# Files with respondents only, or without the weights of nonrespondents

mr_data <- function(n = 1500, seed = 11) {
  set.seed(seed)
  x <- rnorm(n)
  h <- rbinom(n, 1, 0.5)
  y <- 1 + 0.7 * x + 0.3 * h + rnorm(n, 0, 0.8)
  w <- 5 * exp(0.3 * x)
  r <- runif(n) < plogis(0.7 - 0.5 * y + 0.3 * h)
  list(d = data.frame(y = ifelse(r, y, NA), x, h, w), r = r,
       T = c("(Intercept)" = sum(w), x = sum(w * x), h = sum(w * h)))
}

test_that("respondents only: same Y1 and Y3, no Y2", {
  s <- mr_data()
  for (m in c("sample", "respondents")) {
    fit <- function(d) ps_nmar(y ~ x + h, ~ h, d, s$T, weights = "w", model = m,
                               method = "chang_kott", imputation = "mean")
    a <- fit(s$d)
    b <- fit(s$d[s$r, ])
    na <- s$d
    na[!s$r, c("x", "h", "w")] <- NA
    k <- fit(na)
    expect_equal(coef(b), coef(a))
    expect_equal(b$estimates[c("Y1", "Y3")], a$estimates[c("Y1", "Y3")])
    expect_equal(b$estimates, k$estimates)
    expect_equal(b$se[1:3], k$se[1:3])
    expect_true(is.na(b$estimates[["Y2"]]) && is.na(b$se[["Y2_sandwich"]]))
    expect_lt(abs(b$se[["Y1_sandwich"]] / a$se[["Y1_sandwich"]] - 1), 0.02)
    expect_true(is.finite(b$se[["Y3_sandwich"]]))
    # not the respondents' total divided by N
    expect_gt(abs(b$estimates[["Y3"]] - sum(s$d$w[s$r] * s$d$y[s$r]) / s$T[[1]]), 0.1)
    expect_output(print(b), "No rows for nonrespondents")
  }
})

test_that("respondents only: draws, sampling error of N and other functions", {
  s <- mr_data()
  dr <- s$d[s$r, ]
  fit <- function(T, ...) ps_nmar(y ~ x + h, ~ h, dr, T, weights = "w",
                                  method = "chang_kott", ...)
  b <- fit(s$T, imputation = "mean")
  expect_equal(fit(s$T, seed = 1)$estimates, b$estimates)
  na <- s$d
  na$w[!s$r] <- NA
  k <- ps_nmar(y ~ x + h, ~ h, na, s$T, weights = "w", method = "chang_kott",
               M = 400L, seed = 1)
  expect_equal(k$estimates[["Y3"]], b$estimates[["Y3"]], tolerance = 0.01)
  # V_T for N only: the variance rises by (d estimate / d N)^2 var(N)
  v <- (0.05 * s$T[[1]])^2
  e <- fit(nmar_totals(s$T, vcov = c(v, 0, 0), from = "external"), imputation = "mean")
  h <- 1e-4 * s$T[[1]]
  up <- fit(s$T + c(h, 0, 0), imputation = "mean")$estimates
  lo <- fit(s$T - c(h, 0, 0), imputation = "mean")$estimates
  g <- (up - lo)[c("Y1", "Y3")] / (2 * h)
  # the first-phase part may differ slightly, V_T dominates
  expect_equal(unname(sqrt(e$se[c(1, 3)]^2 - b$se[c(1, 3)]^2)),
               unname(abs(g) * sqrt(v)), tolerance = 0.02)
  expect_error(nmar_select(b, ~ h), "no rows for nonrespondents")
  expect_error(nmar_impute(b), "no rows for nonrespondents")
  expect_error(nmar_boot(b, B = 5L, type = "unconditional"), "rows and sampling weights")
  expect_silent(u <- nmar_sensitivity(b))
  expect_true(all(is.na(u$union["Y2", ])) && all(is.finite(u$union["Y3", ])))
})

test_that("a covariate with a known total can take the role of the outcome", {
  s <- mr_data()
  dr <- s$d[s$r, ]
  T <- c(s$T[1], y = 1.1 * sum(dr$w * dr$y) / sum(dr$w) * s$T[[1]])
  f <- ps_nmar(y ~ x + h, ~ 1, dr, T, weights = "w", method = "chang_kott",
               calib = ~ y, imputation = "mean")
  expect_equal(f$estimates[["Y1"]], T[["y"]] / T[[1]])
  expect_lt(f$se[["Y1_sandwich"]], 1e-6)
  p <- plogis(drop(cbind(1, dr$y) %*% f$coefficients$response))
  expect_equal(unname(colSums(cbind(1, dr$y) * dr$w / p)), unname(T))
})
