# Outcome families in the sample route and families from distributions3

ns <- function(x) get(x, envir = asNamespace("NMAR"))
quiet <- function(e) suppressWarnings(suppressMessages(e))

sim_s <- function(draw, gy, n = 1200, seed = 1, link = plogis) {
  set.seed(seed)
  x <- rnorm(n)
  v <- rbinom(n, 1, 0.5)
  y <- draw(1 + 0.5 * x + 0.2 * v)
  R <- runif(n) < link(0.5 - gy * mean(y) + gy * y + 0.2 * v)
  list(d = data.frame(x, v, y = ifelse(R, y, NA)), y = y,
       tot = c("(Intercept)" = n, x = sum(x), v = sum(v)))
}
dr <- list(binomial = function(e) rbinom(length(e), 1, plogis(e - 1)),
           poisson = function(e) rpois(length(e), exp(e / 2)),
           Gamma = function(e) rgamma(length(e), 4, 4 / exp(e / 2)),
           nb = function(e) rnbinom(length(e), mu = exp(e / 2), size = 3),
           beta = function(e) rbeta(length(e), 6 * plogis(e - 1), 6 * plogis(1 - e)))

check_derivatives <- function(f, tol = 1e-6) {
  D <- f$d
  xi <- unname(f$xi)
  M1 <- if (D$method == "chang_kott") ns(".ck_M")(xi, D) else NULL
  A <- ns(".A_stack")(xi, D, M1)
  N <- ns(".num_jac")(function(z) ns(".U_stack")(z, D, M1), xi, rel = 1e-5, typ = D$typ)
  expect_lt(max(abs(A - N)) / max(abs(A)), tol)
  m <- ns(".mom_Rc")(xi, D, f$nr$X, f$nr$V)
  a <- ns(".grad_m0_lodds")(xi, D, f$nr$X, f$nr$V, m, f$nr$w)
  b <- ns(".num_jac")(function(z) sum(ns(".mom_Rc")(z, D, f$nr$X, f$nr$V)$m0), xi,
                      rel = 1e-5, typ = D$typ)
  expect_lt(max(abs(a - b)) / max(abs(a)), tol)
}

test_that("sample route: GLM families", {
  skip_on_cran() # slow
  fam <- list(binomial = binomial(), poisson = poisson(), Gamma = Gamma("log"))
  gy <- c(binomial = -0.7, poisson = -0.3, Gamma = -0.4)
  for (k in names(fam)) for (m in c("calibration", "chang_kott")) {
    s <- sim_s(dr[[k]], gy[[k]], n = 1500, seed = 4)
    f <- ps_nmar(y ~ x + v, ~ v, s$d, s$tot, family = fam[[k]], method = m,
                 imputation = "mean", control = ps_control(n_gh = 60L))
    expect_true(f$converged)
    check_derivatives(f, 1e-5)
    expect_lt(abs(f$estimates[["Y1"]] - mean(s$y)), 4 * f$se[["Y1_sandwich"]])
    expect_equal(f$estimates[["Y1"]], f$estimates[["Y2"]], tolerance = 0.05)
    # f_R f_0 mix back to f_S: E_S(Y | x) = mu
    mu <- fam[[k]]$linkinv(drop(f$full$X %*% f$xi[1:3]))
    expect_equal(unname(predict(f, type = "population")), unname(mu), tolerance = 1e-6)
  }
  expect_output(print(f), "Gamma\\(log\\) model before nonresponse")
  expect_error(ps_nmar(y ~ x + v, ~ v, s$d, s$tot, family = poisson(), method = "mle"),
               "Gaussian model only")
})

test_that("binary outcome: closed form of the respondents' probability", {
  s <- sim_s(dr$binomial, -0.7, seed = 2)
  f <- ps_nmar(y ~ x + v, ~ v, s$d, s$tot, family = binomial(), imputation = "mean")
  xi <- f$xi
  p <- function(y) plogis(xi[["resp:(Intercept)"]] + xi[["resp:v"]] * s$d$v + xi[["resp:y"]] * y)
  mu <- plogis(xi[[1]] + xi[[2]] * s$d$x + xi[[3]] * s$d$v)
  pr <- mu * p(1) / (mu * p(1) + (1 - mu) * p(0))
  expect_equal(unname(predict(f, type = "respondents")), pr, tolerance = 1e-12)
  # ML of the outcome model given gamma: maximum of the respondents' likelihood
  ll <- function(b) {
    m <- plogis(drop(f$d$X %*% b))
    r <- !is.na(s$d$y)
    q <- m * p(1)[r] / (m * p(1)[r] + (1 - m) * p(0)[r])
    sum(dbinom(s$d$y[r], 1, q, log = TRUE))
  }
  g <- ns(".num_jac")(ll, unname(xi[1:3]))
  expect_lt(max(abs(g)), 1e-4)
})

test_that("other functions accept the new families", {
  skip_on_cran() # slow
  s <- sim_s(dr$Gamma, -0.4, n = 900, seed = 5)
  f <- ps_nmar(y ~ x + v, ~ v, s$d, s$tot, family = Gamma("log"), imputation = "mean")
  u <- residuals(f, "pit")
  expect_gt(ks.test(u, "punif")$p.value, 0.001)
  d <- f$d
  i <- 7
  sp <- ns(".split")(unname(f$xi), d)
  mu <- exp(sum(d$X[i, ] * sp$beta))
  nu <- exp(sp$disp)
  h <- function(y) dgamma(y, nu, nu / mu) * plogis(sum(d$V[i, ] * sp$gV) + sp$gy * y)
  expect_equal(u[[i]], integrate(h, 0, d$y[i], rel.tol = 1e-10)$value /
                 integrate(h, 0, Inf, rel.tol = 1e-10)$value, tolerance = 1e-6)
  g <- nmar_gof(f, B = 15, seed = 1)
  expect_named(g$statistic, c("KS", "CM", "AD"))
  q <- nmar_select(f, data = s$d)
  expect_true(all(is.finite(q$table$logLik)))
  b <- quiet(nmar_boot(f, B = 10, type = "unconditional", seed = 1))
  expect_true(all(is.finite(b$se[c("Y1", "Y2", "Y3")])))
  expect_s3_class(quiet(nmar_sensitivity(f)), "nmar_sensitivity")
  expect_s3_class(nmar_bias(f), "nmar_bias")
  expect_equal(nrow(nmar_impute(f, M = 2, seed = 1)), 2 * f$nr$n)
  s <- sim_s(dr$binomial, -0.7, n = 900, seed = 6)
  f <- ps_nmar(y ~ x + v, ~ v, s$d, s$tot, family = binomial(), imputation = "mean")
  expect_named(nmar_gof(f, B = 15, seed = 1)$statistic, "HL")
  expect_equal(nrow(nmar_select(f, data = s$d)$table), 2)
  s$d$w <- 5
  s$d$cl <- rep(1:90, each = 10)
  f <- ps_nmar(y ~ x + v, ~ v, s$d, 5 * s$tot, family = binomial(), weights = "w",
               cluster = "cl", imputation = "mean", informative = TRUE)
  expect_length(nmar_gof(f)$statistic, 1)
  skip_if_not_installed("survey")
  r <- nmar_replicate(f, data = s$d, seed = 1)
  expect_equal(unname(r$se[c("Y1", "Y2", "Y3")]), unname(f$se[1:3]), tolerance = 0.1)
})

test_that("double-exponential rule", {
  r <- ns(".de_rule")(61L)
  expect_equal(sum(r$w), 1, tolerance = 1e-10)
  z <- ifelse(r$lu < r$lv, qnorm(r$lu, log.p = TRUE),
              qnorm(r$lv, lower.tail = FALSE, log.p = TRUE))
  expect_equal(sum(r$w * z^4), 3, tolerance = 1e-8)
  expect_equal(sum(r$w * plogis(1 - 2 * z)),
               integrate(function(z) dnorm(z) * plogis(1 - 2 * z), -Inf, Inf,
                         rel.tol = 1e-12)$value, tolerance = 1e-9)
  # exponential tilting: E exp(2 Z) with the mass far in the tail
  expect_equal(sum(r$w * exp(2 * z)), exp(2), tolerance = 1e-7)
})

test_that("distribution objects reproduce the built-in families", {
  skip_on_cran() # slow
  skip_if_not_installed("distributions3", "0.3.0")
  N <- nmar_family(function(mu, sigma) distributions3::Normal(mu = mu, sigma = sigma))
  G <- nmar_family(function(mu, shape) distributions3::Gamma(shape = shape, rate = shape / mu),
                 link = "log")
  P <- nmar_family(function(mu) distributions3::Poisson(lambda = mu), link = "log")
  cmp <- function(a, b, tol) {
    expect_equal(unname(a$xi), unname(b$xi), tolerance = tol)
    expect_equal(a$estimates, b$estimates, tolerance = tol)
    expect_equal(a$se[1:3], b$se[1:3], tolerance = 10 * tol)
  }
  s <- sim_s(function(e) rnorm(length(e), e, 0.6), -0.5, n = 700, seed = 3)
  g <- function(...) ps_nmar(y ~ x + v, ~ v, s$d, s$tot, imputation = "mean", ...)
  cmp(g(family = N), g(), 1e-6)
  cmp(g(family = N, model = "respondents"), g(model = "respondents"), 1e-6)
  s <- sim_s(dr$Gamma, -0.4, n = 700, seed = 3)
  cmp(g(family = G), g(family = Gamma("log")), 1e-6)
  cmp(quiet(g(family = G, model = "respondents")),
      quiet(g(family = Gamma("log"), model = "respondents")), 1e-6)
  s <- sim_s(dr$poisson, -0.3, n = 700, seed = 3)
  cmp(g(family = P), g(family = poisson()), 1e-6)
  cmp(g(family = P, model = "respondents"), g(family = poisson(), model = "respondents"), 1e-6)
})

test_that("further distributions: estimates, derivatives, output", {
  skip_on_cran() # slow
  skip_if_not_installed("distributions3", "0.3.0")
  NB <- nmar_family(function(mu, size) distributions3::NegativeBinomial(mu = mu, size = size),
                  link = "log")
  B <- nmar_family(function(mu, phi) distributions3::Beta(alpha = mu * phi, beta = (1 - mu) * phi),
                 link = "logit")
  Z <- nmar_family(function(mu, pi) distributions3::ZIPoisson(lambda = mu, pi = pi),
                 link = "log", aux = c(pi = "logit"), start = c(pi = 0.2))
  dr$zip <- function(e) rpois(length(e), exp(e / 2)) * (runif(length(e)) > 0.2)
  fam <- list(nb = NB, beta = B, zip = Z)
  gy <- c(nb = -0.25, beta = -1.5, zip = -0.3)
  for (k in names(fam)) for (md in c("sample", "respondents")) {
    s <- sim_s(dr[[k]], gy[[k]], n = 800, seed = 7)
    f <- quiet(ps_nmar(y ~ x + v, ~ v, s$d, s$tot, family = fam[[k]], model = md,
                       imputation = "mean"))
    expect_true(f$converged)
    check_derivatives(f, 2e-5)
    expect_lt(abs(f$estimates[["Y1"]] - mean(s$y)), 4 * f$se[["Y1_sandwich"]])
  }
  expect_output(print(summary(f)), "logit\\(pi\\)")
  expect_named(f$coefficients$dispersion, "logit(pi)")
  expect_output(print(NB), "log link|link: log")
  z <- quiet(ps_nmar(y ~ x + v, ~ v, s$d, s$tot, family = Z, imputation = "draw", seed = 1))
  expect_true(all(is.finite(z$estimates)))
  expect_length(quiet(nmar_gof(f, B = 5, seed = 1))$statistic, 1)
})

test_that("fixed parameters, tails and errors", {
  skip_if_not_installed("distributions3", "0.3.0")
  L <- nmar_family(function(mu, sigma) distributions3::LogNormal(log_mu = mu, log_sigma = sigma),
                 fixed = list(sigma = 0.4))
  s <- sim_s(function(e) exp(rnorm(length(e), e / 3, 0.4)), -0.6, n = 600, seed = 1)
  expect_warning(f <- ps_nmar(y ~ x + v, ~ v, s$d, s$tot, family = L, imputation = "mean"),
                 "infinite in the sample")
  expect_equal(f$d$D, 0)
  expect_warning(ps_nmar(y ~ x + v, ~ v, s$d, s$tot, family = L, model = "respondents",
                         imputation = "mean"), "infinite")
  fam <- ns(".dist_family")(nmar_family(function(mu, shape)
    distributions3::Gamma(shape = shape, rate = shape / mu), "log"), 30L)
  bf <- ns(".resp_family")(Gamma("log"), 30L)
  for (g in c(-1.5, -1, -0.5, 0, 1)) for (k in 1:2)
    expect_equal(fam$finite_ip(c(1, 2), log(2), g, "logit", k),
                 bf$finite_ip(c(1, 2), log(2), g, "logit", k))
  expect_error(nmar_family("NBI"), "must be a function")
  expect_error(nmar_family(function(mu, s) NULL, aux = c(t = "log")), "Not among")
  expect_error(ps_nmar(y ~ x + v, ~ v, s$d, s$tot,
                       family = nmar_family(function(mu) mu)), "distribution object")
})

test_that("expectations under a Gamma model are accurate for every shape", {
  # with Gauss-Laguerre nodes E log(y) was wrong by 0.02 for shape 1 and 0.8 for 0.3
  f <- ns(".resp_family")(Gamma("log"), 30L)
  mu <- c(0.5, 2)
  for (nu in c(0.1, 0.3, 1, 2, 10, 1000)) {
    for (gy in c(0, 0.5, -0.3 * min(nu, 3 * sqrt(nu)))) {
      nd <- f$nodes(mu, log(nu), gy)
      # f(y) exp(-gy y) is a Gamma density with rate nu / mu + gy
      W <- nd$om * exp(-gy * nd$Y)
      e <- function(g) unname(rowSums(W * g(nd$Y)) / rowSums(W))
      rate <- nu / mu + gy
      expect_equal(rowSums(nd$om), c(1, 1))
      expect_equal(log(rowSums(W)), -nu * log1p(gy * mu / nu), tolerance = 1e-9)
      expect_equal(e(identity), nu / rate, tolerance = 1e-9)
      expect_equal(e(log), digamma(nu) - log(rate), tolerance = 1e-9)
      expect_equal(e(function(y) log(y)^2), trigamma(nu) + (digamma(nu) - log(rate))^2,
                   tolerance = 1e-8)
    }
  }
})
