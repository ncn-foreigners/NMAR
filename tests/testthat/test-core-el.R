many <- function(K, n = 1500, W = 1, seed = 1) {
  set.seed(seed)
  N <- n * W
  v <- rbinom(N, 1, .4)
  Z <- matrix(rnorm(N * (K - 2)), N, dimnames = list(NULL, paste0("z", 1:(K - 2))))
  y <- 2 + .4 * v + .7 * Z[, 1] + rnorm(N)
  R <- runif(N) < plogis(1.1 + .3 * v - .6 * y)
  S <- sample(N, n)
  list(d = data.frame(v, Z, y = ifelse(R, y, NA), w = W)[S, ],
       tot = colSums(cbind("(Intercept)" = 1, v = v, Z)),
       f = stats::reformulate(c("v", colnames(Z)), "y"))
}
elfit <- function(s, m, ...) ps_nmar(s$f, ~ v, s$d, s$tot, weights = "w", method = m,
                                     model = "respondents", imputation = "mean", ...)

test_that("empirical likelihood equals Chang-Kott when just identified", {
  s <- many(3, W = 5)
  a <- elfit(s, "chang_kott")
  b <- elfit(s, "el")
  expect_equal(coef(a), coef(b), tolerance = 1e-9)
  expect_equal(a$se, b$se, tolerance = 1e-9)
  expect_equal(unname(b$cal_factor), rep(1, b$r), tolerance = 1e-9)
  expect_equal(b$method, "el")
})

test_that("weights reproduce all totals and the ratio statistic is close to J", {
  s <- many(6, n = 4000, W = 5)
  b <- elfit(s, "el")
  w <- weights(b)
  expect_true(all(w > 0))
  expect_equal(colSums(b$cal$C * w), s$tot, tolerance = 1e-9, ignore_attr = TRUE)
  expect_equal(sum(w * b$d$y) / b$N, unname(b$estimates["Y1"]))
  J <- nmar_diagnostics(b)$J
  expect_equal(b$el_ratio[["df"]], 3)
  expect_equal(b$el_ratio[["statistic"]], J$J, tolerance = .1)
  expect_output(print(summary(b)), "Empirical likelihood ratio for the 3")
  expect_equal(coef(b), coef(elfit(s, "chang_kott")), tolerance = .05)
})

test_that("derivatives of the empirical likelihood profile", {
  s <- many(6, W = 3)
  b <- elfit(s, "el")
  d <- b$d
  ig <- ns(".idx_gamma")(d)
  x <- unname(b$xi)
  x[ig] <- x[ig] + c(.05, -.04, .03)
  wg <- ns(".with_gamma")
  pr <- ns(".el_profile")
  p <- pr(x, d)
  g <- ns(".num_jac")(function(z) pr(wg(x, d, z), d)$value, x[ig], rel = 1e-5)
  H <- ns(".num_jac")(function(z) pr(wg(x, d, z), d)$grad, x[ig])
  expect_equal(unname(p$grad), drop(g), tolerance = 1e-6)
  expect_equal(unname(p$H), H, tolerance = 1e-6)
  L <- ns(".el_L")
  u <- c(-.5, -.0101, -.0099, 0, .0099, .0101, 2)
  h <- 1e-5
  expect_equal(L(u)$L0, ifelse(u == 0, 1, log1p(u) / u))
  expect_equal(L(u)$L1, (L(u + h)$L0 - L(u - h)$L0) / (2 * h), tolerance = 1e-7)
  expect_equal(L(u)$L2, (L(u + h)$L1 - L(u - h)$L1) / (2 * h), tolerance = 1e-7)
})

test_that("both routes, a design, sensitivity and impossible totals", {
  skip_on_cran() # slow
  s <- sim_ps(1500, seed = 3)
  a <- ps_nmar(f_out, f_resp, s$data, s$totals, method = "el", imputation = "mean")
  expect_true(a$converged)
  expect_equal(a$el_ratio[["df"]], 1)
  k <- ps_nmar(f_out, f_resp, s$data, s$totals, method = "el", imputation = "mean",
               cluster = rep(1:100, 15))
  expect_true(is.na(k$el_ratio[["p.value"]]))
  expect_equal(k$estimates, a$estimates)
  expect_s3_class(nmar_sensitivity(a), "nmar_sensitivity")
  # each mean is inside the range, but the combination is not attainable
  d <- a$d
  C <- cbind(1, c(0, 0, 1), c(0, 1, 0))
  expect_false(ns(".el_inner")(c(2, 2, 2), C, c(6, 4, 4))$conv)
  expect_true(ns(".el_inner")(c(2, 2, 2), C, c(6, 2.5, 2.5))$conv)
})
