test_that("quadrature rules are accurate", {
  gh <- ns(".gh_normal")(30)
  expect_equal(sum(gh$w), 1, tolerance = 1e-12)
  expect_equal(sum(gh$w * gh$z^4), 3, tolerance = 1e-10)
  gl <- ns(".gl_rule")(20)
  expect_equal(sum(gl$w * gl$x^10), 2 / 11, tolerance = 1e-12)
  for (nu in c(0.7, 4, 60)) {
    g <- ns(".gamma_rule")(30, nu)
    expect_equal(sum(g$w * g$x^2), nu * (nu + 1), tolerance = 1e-10)
  }
})

test_that("link functions are consistent, also in the tails", {
  for (l in c("logit", "probit", "cloglog")) {
    k <- ns(".make_link")(l)
    e <- c(-3, -0.5, 0, 0.7, 1.4)
    h <- 1e-6
    Fd <- (k$p(e + h) - k$p(e - h)) / (2 * h)
    expect_equal(k$r1(e), Fd / k$p(e), tolerance = 1e-7)
    expect_equal(k$r0(e), Fd / k$q(e), tolerance = 1e-7)
    expect_equal(k$d1(e), (k$r1(e + h) - k$r1(e - h)) / (2 * h), tolerance = 1e-7)
    expect_equal(k$d0(e), (k$r0(e + h) - k$r0(e - h)) / (2 * h), tolerance = 1e-7)
    expect_equal(k$ip(e), 1 / k$p(e))
    expect_equal(exp(k$lo(e)), k$q(e) / k$p(e))
    expect_equal(exp(k$logp(e)), k$p(e))
    expect_equal(k$linkfun(k$p(e)), e)
  }
  k <- ns(".make_link")("logit")
  expect_equal(k$r1(-40), 1)
  expect_equal(k$r1(ns(".make_link")("cloglog")$linkfun(0.5)), k$r1(log(log(2))))
  expect_equal(ns(".make_link")("cloglog")$r1(-800), 1)
})

test_that("aliased columns are found", {
  M <- cbind(a = 1, b = 1:10, c = 2 + 3 * (1:10), d = rnorm(10), e = 0)
  expect_setequal(ns(".aliased")(M), c("c", "e"))
})

test_that("analytic derivatives match numerical ones for every link", {
  s <- sim_ps(700)
  for (l in c("logit", "probit", "cloglog")) {
    fit <- ps_nmar(f_out, f_resp, s$data, s$totals, link = l, target = exp,
                   imputation = "mean")
    d <- fit$d
    x <- unname(fit$xi) + 0.01
    nj <- ns(".num_jac")
    A <- ns(".A_stack")(x, d)
    An <- nj(function(q) ns(".U_stack")(q, d), x, typ = d$typ)
    expect_lt(max(abs(A - An) / apply(abs(An), 1, max)), 1e-6)
    ga <- colSums(ns(".scores_resp")(x, d))
    gn <- drop(nj(function(q) ns(".ll_resp")(q, d), x, typ = d$typ))
    expect_lt(max(abs(ga - gn)) / max(abs(ga)), 1e-6)
  }
})

test_that("Jacobians of the other estimating equations are correct", {
  skip_on_cran() # slow
  nj <- ns(".num_jac")
  chk <- function(x, d, tol = 1e-6) {
    A <- ns(".A_stack")(x, d)
    An <- nj(function(q) ns(".U_stack")(q, d), x, typ = d$typ)
    expect_lt(max(abs(A - An) / apply(abs(An), 1, max)), tol)
  }
  s <- sim_ps(700)
  for (l in c("logit", "probit", "cloglog")) {
    fit <- ps_nmar(f_out, f_resp, s$data, s$totals, link = l, imputation = "mean")
    d <- fit$d
    d$method <- "mle"
    chk(unname(fit$xi) + 0.01, d)
  }
  for (f in c("gaussian", "binomial", "poisson", "Gamma")) {
    r <- sim_resp(f, 1500)
    for (l in c("logit", "probit", "cloglog")) {
      if (f %in% c("poisson", "Gamma") && l == "probit") next   # E_R(1/p) infinite
      fit <- ps_nmar(y ~ v + z, ~ v, r$data, r$totals[1], model = "respondents",
                     link = l, method = "mip", imputation = "mean",
                     family = if (f == "Gamma") Gamma("log") else f)
      # log(y) in the Gamma shape score is integrated less accurately
      chk(unname(fit$xi) + 0.01, fit$d, if (f == "Gamma") 1e-5 else 1e-6)
    }
  }
})

test_that("second derivatives of the outcome links are correct", {
  e <- c(0.3, 0.8, 1.7)
  for (l in c("identity", "log", "logit", "probit", "cloglog", "cauchit",
              "inverse", "sqrt", "1/mu^2")) {
    k <- c(make.link(l), link = l)
    h <- 1e-5
    expect_equal(ns(".d2mu")(k, e), (k$mu.eta(e + h) - k$mu.eta(e - h)) / (2 * h),
                 tolerance = 1e-6)
  }
  r <- sim_resp("Gamma", 1500)
  for (l in c("log", "identity", "inverse")) {
    fit <- ps_nmar(y ~ v + z, ~ v, r$data, r$totals, model = "respondents",
                   family = Gamma(l), imputation = "mean")
    d <- fit$d
    x <- unname(fit$xi)
    i <- ns(".idx_theta")(d)
    An <- ns(".num_jac")(function(q) colSums(ns(".scores_theta")(q, d)), x, typ = d$typ)
    A <- ns(".jac_glm")(x, d)
    expect_lt(max(abs(A - An) / apply(abs(An), 1, max)), 1e-6)
  }
})

test_that("gradients of the imputation estimators are correct", {
  # Gamma: log(y) in the shape score is integrated less accurately
  chk <- function(fit, tol = 1e-6) {
    d <- fit$d
    nr <- fit$nr
    x <- unname(fit$xi)
    for (k in c("Y2", "Y3")) {
      num <- ns(".num_jac")(function(q) ns(".estimators")(q, d, nr, "mean")[k] * d$N,
                            x, rel = 1e-5, typ = d$typ)
      an <- if (k == "Y2") {
        ns(".grad_m0_lodds")(x, d, nr$X, nr$V, ns(".mom_Rc")(x, d, nr$X, nr$V), nr$w)
      } else {
        kk <- ns(".kernel")(x, d)
        pz <- ns(".p_z0")(x, d, kk)
        m <- ns(".mom_Rc")(x, d, k = kk)
        W <- sum(nr$w)
        ns(".grad_m0_lodds")(x, d, d$X, d$V, m, W * pz, W * pz * (m$m0 - sum(pz * m$m0)))
      }
      expect_lt(max(abs(an - num)) / max(abs(num)), tol)
    }
  }
  s <- sim_ps(600)
  s$data$w <- runif(600, 1, 5)
  tot <- colSums(model.matrix(~ gender + age + earners + hhsize + distB, s$data) * s$data$w)
  for (l in c("logit", "probit", "cloglog")) {
    chk(ps_nmar(f_out, f_resp, s$data, tot, weights = "w", link = l, target = exp,
                imputation = "mean"))
  }
  for (f in c("gaussian", "binomial", "poisson", "Gamma")) {
    r <- sim_resp(f, 1500)
    chk(ps_nmar(y ~ v + z, ~ v, r$data, r$totals, model = "respondents",
                family = if (f == "Gamma") Gamma("log") else f, imputation = "mean"),
        tol = if (f == "Gamma") 1e-5 else 1e-6)
  }
})

test_that("samplers draw from f_R and f_0", {
  skip_on_cran() # slow
  s <- sim_ps(400)
  for (l in c("logit", "probit")) {
    fit <- ps_nmar(f_out, f_resp, s$data, s$totals, link = l)
    d <- fit$d
    x <- unname(fit$xi)
    i <- rep(1L, 1e5)
    k <- ns(".kernel")(x, d, d$X[1, , drop = FALSE], d$V[1, , drop = FALSE])
    set.seed(1)
    expect_equal(mean(ns(".rdraw")(x, d, d$X[i, ], d$V[i, ], "R")), sum(k$W1 * k$Y),
                 tolerance = 2e-3)
    expect_equal(mean(ns(".rdraw")(x, d, d$X[i, ], d$V[i, ], "Rc")), sum(k$W0 * k$Y),
                 tolerance = 2e-3)
  }
  for (f in c("gaussian", "binomial", "poisson", "Gamma")) for (l in c("logit", "cloglog")) {
    r <- sim_resp(f, 1500)
    fit <- ps_nmar(y ~ v + z, ~ v, r$data, r$totals, model = "respondents", link = l,
                   family = if (f == "Gamma") Gamma("log") else f)
    d <- fit$d
    x <- unname(fit$xi)
    i <- rep(1L, 4e4)
    k <- ns(".kernel")(x, d, d$X[1, , drop = FALSE], d$V[1, , drop = FALSE])
    set.seed(1)
    y0 <- ns(".rdraw")(x, d, d$X[i, ], d$V[i, ], "Rc")
    expect_lt(abs(mean(y0) - sum(k$W0 * k$Y)) / (sd(y0) / 200), 4.5)
  }
})
