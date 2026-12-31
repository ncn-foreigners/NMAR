# Outcome families -----------------------------------------------------------
#
# A family describes f(y | z; phi) with phi = (beta, disp) and is used for f_R
# (model = "respondents") and f_S (model = "sample"). disp is a vector of D
# dispersion or shape parameters: log(sigma) (gaussian), log(shape) (Gamma), or
# those of a distributions3 object (see nmar_family()). A family supplies
#   fit      ML fit,
#   logf     log density,
#   nodes    nodes Y (n x K) and weights om (rows summing to 1) for expectations
#            under f, accurate also under f(y) exp(-gy y),
#   kb, kd   scores d log f / d eta and list of d log f / d disp_j,
#   dk       their derivatives bb, bd (list), dd (list of lists),
#   cdf, qf  distribution and quantile functions (continuous families),
#   draw_R   draws from f; draw_0 draws from f_0 prop. to f (1 - p) / p,
#   finite_ip  is E(1 / p^k) finite?

.resp_family <- function(family, n_gh) {
  if (inherits(family, "nmar_family")) return(.dist_family(family, n_gh))
  if (is.character(family) && length(family) == 1L) {
    if (family == "lognormal") return(.lognormal_family(n_gh))
    if (family == "exponential") return(.exponential_family(n_gh))
    if (family == "normal") family <- "gaussian"
  }
  if (is.character(family)) family <- get(family, mode = "function")
  if (is.function(family)) family <- family()
  if (!inherits(family, "family")) {
    stop("`family` must be a family object or made by nmar_family().")
  }
  nm <- family$family
  if (!nm %in% c("gaussian", "binomial", "poisson", "Gamma")) {
    stop("Supported families: gaussian, binomial, poisson, Gamma, \"lognormal\", ",
         "\"exponential\"; for other distributions see nmar_family().")
  }
  gh <- .gh_normal(n_gh)
  linkinv <- family$linkinv
  linkfun <- family$linkfun
  mueta <- family$mu.eta
  out <- list(name = nm, glm = family, linkinv = linkinv, mueta = mueta,
              D = if (nm %in% c("gaussian", "Gamma")) 1L else 0L,
              dnames = switch(nm, gaussian = "log(sigma)", Gamma = "log(shape)"),
              discrete = nm %in% c("binomial", "poisson"))
  out$check <- function(y) {
    if (nm == "binomial" && !all(y %in% c(0, 1))) {
      stop("family = binomial requires a 0/1 outcome.")
    }
    if (nm == "poisson" && (any(y < 0) || any(y != round(y)))) {
      stop("family = poisson requires non-negative integer outcomes.")
    }
    if (nm == "Gamma" && any(y <= 0)) {
      stop("family = Gamma requires positive outcomes.")
    }
  }
  out$fit <- function(X, y, m = NULL, start = NULL) {
    m <- if (is.null(m)) rep(1, length(y)) else m / mean(m)
    one <- function(..., eps = 1e-14) suppressWarnings(stats::glm.fit(
      X, y, weights = m, family = family,
      control = stats::glm.control(epsilon = eps, maxit = 200L), ...))
    f <- tryCatch(one(start = start), error = function(e)
      one(etastart = rep(linkfun(sum(m * y) / sum(m)), length(y))))
    # the deviance can change by more than 1e-14 because of rounding only
    if (!f$converged) {
      f$converged <- tryCatch(one(start = f$coefficients, eps = 1e-11)$iter <= 2L,
                              error = function(e) FALSE)
    }
    mu <- f$fitted.values
    disp <- switch(nm,
      gaussian = log(mean(m * (y - mu)^2)) / 2,
      Gamma = {
        s <- mean(m * (y / mu - 1 - log(y / mu)))
        h <- function(l) l - digamma(exp(l)) - s
        stats::uniroot(h, c(-10, 25), tol = 1e-13)$root
      }, numeric(0))
    # Separation: no information about some combination of the coefficients. Fitted
    # probabilities close to 0 or 1 alone can come from extreme covariate values.
    sep <- nm == "binomial" && any(mu < 1e-8 | mu > 1 - 1e-8) && {
      Q <- qr.Q(qr(X * sqrt(m)))
      min(eigen(crossprod(Q * sqrt(f$weights / m)), TRUE, TRUE)$values) < 1e-6
    }
    list(phi = c(unname(f$coefficients), disp), conv = f$converged && !sep,
         separation = sep)
  }
  out$nodes <- function(mu, disp, gy) {
    n <- length(mu)
    switch(nm,
      gaussian = {
        Y <- outer(mu, exp(disp) * gh$z, `+`)
        om <- matrix(gh$w, n, length(gh$w), byrow = TRUE)
      },
      Gamma = {
        nu <- exp(disp)
        # f_0 of a logit model has rate nu / mu + gy; near 0 it does not exist
        g <- .gamma_rule(n_gh, nu, range(pmax(1 + gy * mu / nu, 0.02)))
        Y <- outer(mu / nu, g$x)
        om <- matrix(g$w, n, length(g$w), byrow = TRUE)
      },
      binomial = {
        Y <- matrix(c(0, 1), n, 2L, byrow = TRUE)
        om <- cbind(1 - mu, mu)
      },
      poisson = {
        top <- stats::qpois(1e-13, max(mu) * max(1, exp(min(-gy, 20))),
                            lower.tail = FALSE) + 5
        if (top > 20000) stop("Poisson support too large to enumerate.")
        y <- 0:top
        Y <- matrix(y, n, length(y), byrow = TRUE)
        om <- exp(outer(log(pmax(mu, 1e-300)), y) - mu - rep(lgamma(y + 1), each = n))
      })
    list(Y = Y, om = om)
  }
  out$logf <- function(y, mu, disp) {
    switch(nm,
      gaussian = stats::dnorm(y, mu, exp(disp), log = TRUE),
      binomial = y * log(mu) + (1 - y) * log1p(-mu),
      poisson = y * log(mu) - mu - lgamma(y + 1),
      Gamma = {
        nu <- exp(disp)
        nu * (disp - log(mu)) - lgamma(nu) + (nu - 1) * log(y) - nu * y / mu
      })
  }
  out$kb <- function(Y, mu, eta, disp) {
    me <- mueta(eta)
    switch(nm,
      gaussian = (Y - mu) * (me * exp(-2 * disp)),
      binomial = (Y - mu) * (me / (mu * (1 - mu))),
      poisson = (Y - mu) * (me / mu),
      Gamma = (Y - mu) * (exp(disp) * me / mu^2))
  }
  out$kd <- function(Y, mu, eta, disp) {
    switch(nm,
      gaussian = list((Y - mu)^2 * exp(-2 * disp) - 1),
      Gamma = {
        nu <- exp(disp)
        list(nu * (disp + 1 - digamma(nu) + log(Y / mu) - Y / mu))
      }, list())
  }
  # Derivatives of the score kernels: bb = d kb / d eta, bd = d kb / d disp =
  # d kd / d eta, dd = d kd / d disp.
  out$dk <- function(Y, mu, eta, disp) {
    me <- mueta(eta)
    m2 <- .d2mu(family, eta)
    V <- family$variance(mu)
    dV <- switch(nm, gaussian = 0, binomial = 1 - 2 * mu, poisson = 1,
                 Gamma = 2 * mu)
    ph <- switch(nm, gaussian = exp(-2 * disp), Gamma = exp(disp), 1)
    out <- list(bb = ph * ((Y - mu) * (m2 / V - me^2 * dV / V^2) - me^2 / V))
    if (nm == "gaussian") {
      out$bd <- list(-2 * ph * (Y - mu) * me)
      out$dd <- list(list(-2 * ph * (Y - mu)^2))
    } else if (nm == "Gamma") {
      out$bd <- list(ph * (Y - mu) * me / V)
      out$dd <- list(list(ph * (disp + 1 - digamma(ph) + log(Y / mu) - Y / mu) +
                            ph * (1 - ph * trigamma(ph))))
    }
    out
  }
  out$cdf <- function(y, mu, disp) {
    switch(nm,
      gaussian = stats::pnorm(y, mu, exp(disp)),
      Gamma = stats::pgamma(y, exp(disp), rate = exp(disp) / mu),
      stop("Tests based on the probability integral transform need a ",
           "continuous outcome."))
  }
  out$qf <- function(u, mu, disp) {
    switch(nm, gaussian = stats::qnorm(u, mu, exp(disp)),
           Gamma = stats::qgamma(u, exp(disp), rate = exp(disp) / mu))
  }
  # E_R(1 / p^k) < Inf? (row-wise). k = 1: f_0 and pi(z) exist; k = 2: the
  # inverse-probability weighted sums have finite variance.
  out$finite_ip <- function(mu, disp, gy, link, k = 1) {
    switch(nm,
      gaussian = rep(link != "probit" || k * gy^2 * exp(2 * disp) < 1,
                     length(mu)),
      Gamma = if (gy >= 0) rep(TRUE, length(mu)) else
        if (link == "probit") rep(FALSE, length(mu)) else
          -k * gy * mu * exp(-disp) < 1,
      poisson = rep(link != "probit" || gy >= 0, length(mu)),
      rep(TRUE, length(mu)))
  }
  out$draw_R <- function(mu, disp) {
    n <- length(mu)
    switch(nm,
      gaussian = stats::rnorm(n, mu, exp(disp)),
      binomial = as.numeric(stats::runif(n) < mu),
      poisson = stats::rpois(n, mu),
      Gamma = stats::rgamma(n, exp(disp), rate = exp(disp) / mu))
  }
  out$draw_0 <- function(mu, disp, vg, gy, link) {
    n <- length(mu)
    if (n == 0L) return(numeric(0))
    if (nm == "binomial") {
      l1 <- link$lo(vg + gy)
      l0 <- link$lo(vg)
      return(as.numeric(stats::runif(n) <
                          stats::plogis(stats::qlogis(mu) + l1 - l0)))
    }
    if (link$name == "logit") {                   # exponential tilting
      return(switch(nm,
        gaussian = stats::rnorm(n, mu - gy * exp(2 * disp), exp(disp)),
        poisson = stats::rpois(n, mu * exp(-gy)),
        Gamma = stats::rgamma(n, exp(disp), rate = exp(disp) / mu + gy)))
    }
    # other links: inverse cdf on a grid (exact enumeration for counts)
    out <- numeric(n)
    for (id in split(seq_len(n), ceiling(seq_len(n) / 500))) {
      if (nm == "poisson") {
        nd <- out_nodes(mu[id], disp, gy)
        Y <- nd$Y
        W <- log(nd$om)
      } else {
        G <- 4001L
        if (nm == "gaussian") {
          z <- seq(-14, 14, length.out = G)
          Y <- outer(mu[id], exp(disp) * z, `+`)
          W <- matrix(stats::dnorm(z, log = TRUE), length(id), G, byrow = TRUE)
        } else {
          nu <- exp(disp)
          x <- exp(seq(log(stats::qgamma(1e-10, nu)),
                       log(4 * stats::qgamma(1e-13, nu, lower.tail = FALSE)),
                       length.out = G))
          Y <- outer(mu[id] / nu, x)
          W <- matrix(stats::dgamma(x, nu, log = TRUE) + log(x),
                      length(id), G, byrow = TRUE)
        }
      }
      W <- W + link$lo(vg[id] + gy * Y)
      W <- exp(W - .rmax(W))
      C <- t(apply(W, 1L, cumsum))
      u <- stats::runif(length(id)) * C[, ncol(C)]
      j <- pmin(rowSums(C < u) + 1L, ncol(C))
      out[id] <- Y[cbind(seq_along(id), j)]
    }
    out
  }
  out_nodes <- out$nodes
  out
}

# family = "lognormal": log(y) is normal with mean x'beta and standard deviation sigma.
# E(1 / p) is finite only if response does not fall with the outcome.
.lognormal_family <- function(n_gh) {
  g <- .resp_family(stats::gaussian(), 2L * n_gh)
  out <- g
  out$name <- "lognormal"
  out$glm <- list(family = "lognormal", link = "identity")
  out$check <- function(y) if (any(y <= 0)) {
    stop("family = \"lognormal\" requires positive outcomes.", call. = FALSE)
  }
  out$fit <- function(X, y, m = NULL, start = NULL) g$fit(X, log(y), m, start)
  out$nodes <- function(mu, disp, gy) {
    nd <- g$nodes(mu, disp, gy)
    list(Y = exp(nd$Y), om = nd$om)
  }
  out$logf <- function(y, mu, disp) g$logf(log(y), mu, disp) - log(y)
  out$kb <- function(Y, mu, eta, disp) g$kb(log(Y), mu, eta, disp)
  out$kd <- function(Y, mu, eta, disp) g$kd(log(Y), mu, eta, disp)
  out$dk <- function(Y, mu, eta, disp) g$dk(log(Y), mu, eta, disp)
  out$cdf <- function(y, mu, disp) g$cdf(log(y), mu, disp)
  out$qf <- function(u, mu, disp) exp(g$qf(u, mu, disp))
  out$finite_ip <- function(mu, disp, gy, link, k = 1) rep(gy >= 0, length(mu))
  out$draw_R <- function(mu, disp) exp(g$draw_R(mu, disp))
  out$draw_0 <- function(mu, disp, vg, gy, link) {
    if (!length(mu)) return(numeric(0))
    .draw_tilt(out, mu, disp, function(Y, i) link$lo(vg[i] + gy * Y), gy)
  }
  out
}

# family = "exponential": the Gamma family with a log link and shape 1.
.exponential_family <- function(n_gh) {
  g <- .resp_family(stats::Gamma("log"), n_gh)
  out <- g
  out$name <- "exponential"
  out$glm <- list(family = "exponential", link = "log")
  out$D <- 0L
  out$dnames <- NULL
  out$check <- function(y) if (any(y <= 0)) {
    stop("family = \"exponential\" requires positive outcomes.", call. = FALSE)
  }
  out$fit <- function(X, y, m = NULL, start = NULL) {
    f <- g$fit(X, y, m, start)
    f$phi <- f$phi[-length(f$phi)]
    f
  }
  out$nodes <- function(mu, disp, gy) g$nodes(mu, 0, gy)
  out$logf <- function(y, mu, disp) g$logf(y, mu, 0)
  out$kb <- function(Y, mu, eta, disp) g$kb(Y, mu, eta, 0)
  out$kd <- function(Y, mu, eta, disp) list()
  out$dk <- function(Y, mu, eta, disp) g$dk(Y, mu, eta, 0)["bb"]
  out$cdf <- function(y, mu, disp) g$cdf(y, mu, 0)
  out$qf <- function(u, mu, disp) g$qf(u, mu, 0)
  out$finite_ip <- function(mu, disp, gy, link, k = 1) g$finite_ip(mu, 0, gy, link, k)
  out$draw_R <- function(mu, disp) g$draw_R(mu, 0)
  out$draw_0 <- function(mu, disp, vg, gy, link) g$draw_0(mu, 0, vg, gy, link)
  out
}

# Second derivative of the inverse link, d^2 mu / d eta^2. Links other than
# those of stats::make.link() use a central difference of mu.eta().
.d2mu <- function(family, eta) {
  me <- family$mu.eta(eta)
  switch(family$link,
    identity = 0 * eta,
    log = me,
    logit = me * (1 - 2 * family$linkinv(eta)),
    probit = -eta * me,
    cloglog = me * (1 - exp(pmin(eta, 700))),
    cauchit = -2 * eta * me / (1 + eta^2),
    inverse = 2 / eta^3,
    sqrt = 0 * eta + 2,
    "1/mu^2" = 0.75 * eta^(-2.5),
    {
      h <- 1e-5 * pmax(abs(eta), 1)
      (family$mu.eta(eta + h) - family$mu.eta(eta - h)) / (2 * h)
    })
}
