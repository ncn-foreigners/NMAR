# Exponential tilting without an instrument --------------------------------
#
# identification = "model". The assumptions are those of method_exptilt.R, except that all
# covariates of the outcome model may be in the response model. Both models give the
# response probability given the covariates only,
#   pi(z) = 1 / (1 + O(z)),  O(z) = E_1{(1 - p) / p | z},
# for a logit link logit pi(z) = v'gamma_v - log E_1{exp(-gamma_y y) | z}. The last term
# identifies gamma_y if it is not linear in v (Beppu et al., 2026). This holds unless the
# outcome is normal with a linear mean, or the covariates are categorical with all their
# interactions: .ml_check().
#
# The outcome model is fitted to the respondents. gamma maximises the likelihood of the
# response indicators given z. Beppu et al. solve the mean-score equations of Riddles, Kim and
# Im (2016). With a(z) = E_1{(1 - p) y | z} and a logit link, the one for gamma_y is
#   sum_R {(1 - p) y - a(z)} + sum (R - pi) a(z) / (1 - pi) = 0.
# The first sum has mean zero only if f_1 is exactly right and says nothing about who responded.
# With a slightly wrong f_1 it moves the solution, or gives one that the response indicators
# clearly reject; with correct models both estimators are equally accurate (?method_exptilt).
#
# The mean is that of respondents' outcomes and E_0(y | z) of nonrespondents.

# pi, l = log O, the derivatives of l with respect to v'gamma_v and gamma_y, and the kernel k.
.ml_terms <- function(xi, d, X, V, k = .kernel(xi, d, X, V)) {
  if (d$link$name == "logit") {
    lv <- rep(-1, nrow(V))
    ly <- -rowSums(k$W0 * k$Y)
  } else {
    A <- -k$W0 * (d$link$r0(k$E) + d$link$r1(k$E))
    lv <- rowSums(A)
    ly <- rowSums(A * k$Y)
  }
  list(k = k, pi = stats::plogis(-k$lodds), lv = lv, ly = ly)
}

# Weights of the units in the equations for gamma, respondents first
.ml_m <- function(d) if (is.null(d$m)) rep(1, nrow(d$V) + nrow(d$V0)) else c(d$m, d$m0)

.q_ml <- function(xi, d) {
  one <- function(X, V, r, m) {
    t <- .ml_terms(xi, d, X, V)
    cbind(V * t$lv, t$ly) * (-m * (r - t$pi))
  }
  list(R = one(d$X, d$V, 1, .mw(d)),
       Rc = one(d$X0, d$V0, 0, if (is.null(d$m0)) 1 else d$m0))
}

# Derivative of sum m (R - pi) u with respect to all parameters for given u. In the equations
# for gamma u depends on the parameters, but these terms have mean zero: this is the expected
# information. With the observed one, 95% intervals of the mean covered it in 75% instead of 93%
# of samples if F was below 10 (1147 samples) and in 88% instead of 94% for F from 10 to 30
# (477), because the likelihood is steepest around its maximum where this is by chance.
.ml_jac <- function(t, u, d, X, V, m, disp, gamma_only = FALSE) {
  G <- u * (m * t$pi * (1 - t$pi))
  J <- cbind(crossprod(G, V * t$lv), crossprod(G, t$ly))
  if (gamma_only) return(unname(J))
  k <- t$k
  e <- function(K) rowSums((k$W0 - k$W1) * K)
  unname(cbind(crossprod(G, X * e(d$fam$kb(k$Y, k$mu, k$eta, disp))),
               if (d$D) .cb(lapply(d$fam$kd(k$Y, k$mu, k$eta, disp),
                                   function(K) colSums(G * e(K)))), J))
}

.jac_ml <- function(xi, d, gamma_only = FALSE) {
  X <- rbind(d$X, d$X0)
  V <- rbind(d$V, d$V0)
  t <- .ml_terms(xi, d, X, V)
  .ml_jac(t, -cbind(V * t$lv, t$ly), d, X, V, .ml_m(d), .split(xi, d)$disp, gamma_only)
}

.ml_score <- list(name = "likelihood", q = .q_ml, jac = .jac_ml)

# For given gamma_y: gamma_v from its likelihood equations, which are well conditioned
# whatever the strength of identification, by Newton steps from gv. With a logit link this is
# a logistic regression with an offset. NULL if f_0 does not exist or if the expected mean of
# nonrespondents is more than one range of the data outside this range (ten for a single
# nonrespondent if the outcome is a count).
.ml_profile <- function(d, phi) {
  X <- rbind(d$X, d$X0)
  V <- rbind(d$V, d$V0)
  R <- rep(c(TRUE, FALSE), c(nrow(d$V), nrow(d$V0)))
  m <- .ml_m(d)
  sc <- colSums(abs(V) * m) + 1e-300
  logit <- d$link$name == "logit"
  s <- .split(c(phi, numeric(d$Q + 1L)), d)
  mu <- d$fam$linkinv(drop(X %*% s$beta))
  lim <- range(d$y) + c(-1, 1) * diff(range(d$y))
  p0 <- stats::weighted.mean(R, m)
  # counts: mu exp(-gamma_y) is E_0(y | z), and the sums need all values up to it
  low <- if (d$fam$name == "poisson") -log((lim[2L] + 9 * diff(range(d$y))) / max(mu)) else -Inf
  function(gy, gv = c(d$link$linkfun(min(max(p0, 0.01), 0.99)), rep(0, d$Q - 1L))) {
    if (gy < low || !all(d$fam$finite_ip(mu, s$disp, gy, d$link$name))) return(NULL)
    k <- tryCatch(.kernel(c(phi, gv, gy), d, X, V), error = function(e) NULL)
    if (is.null(k)) return(NULL)                 # too many counts to enumerate
    at <- function(v) {
      if (!logit) return(.ml_terms(c(phi, v, gy), d, X, V))
      e <- drop(V %*% (v - gv))
      k$lodds <- k$lodds - e
      k$E <- k$E + e
      list(k = k, pi = stats::plogis(-k$lodds), lv = -1)
    }
    s <- tryCatch(.newton(function(v) drop(crossprod(V, m * (R - at(v)$pi))), function(v) {
      t <- at(v)
      crossprod(V, V * (m * t$pi * (1 - t$pi) * t$lv))
    }, gv, scale = sc), error = function(e) list(conv = FALSE))
    if (!s$conv) return(NULL)
    xi <- c(phi, s$par, gy)
    t <- .ml_terms(xi, d, X, V, at(s$par)$k)
    m0 <- rowSums(t$k$W0 * t$k$Y)
    m0 <- sum(m[!R] * m0[!R]) / sum(m[!R])
    if (!isTRUE(m0 >= lim[1L] && m0 <= lim[2L])) return(NULL)
    J <- .ml_jac(t, V, d, X, V, m, s$disp, TRUE)
    iv <- seq_len(d$Q)
    c(t, list(gy = gy, gv = s$par, dgv = -drop(solve(J[, iv], J[, d$Q + 1L])), xi = xi,
              ll = sum(m / mean(m) * stats::plogis((2 * R - 1) * -t$k$lodds, log.p = TRUE))))
  }
}

# Values from gamma_y = 0 outwards in both directions: at(gy, gv) at the cumulated steps
# until it is NULL, and at this limit, which is located by bisection.
.gy_walk <- function(at, zero, steps) {
  P <- list(zero)
  for (s in c(-1, 1)) {
    p <- zero
    go <- function(g) at(g, p$gv + (g - p$gy) * p$dgv)
    for (h in steps) {
      p1 <- go(p$gy + s * h)
      if (is.null(p1)) {
        lo <- 0
        for (j in 1:12) {
          x <- lo + h / 2^j
          q <- go(zero$gy + s * x + (p$gy - zero$gy))
          if (!is.null(q)) lo <- x
        }
        if (lo > 0) P <- c(P, list(go(p$gy + s * lo)))
        break
      }
      P <- c(P, list(p1))
      p <- p1
    }
  }
  P[order(vapply(P, `[[`, 0, "gy"))]
}

# Global maximum of the profile likelihood of gamma_y
.ml_solve <- function(d, phi, ctl) {
  at <- .ml_profile(d, phi)
  no <- list(conv = FALSE)
  zero <- at(0)
  if (is.null(zero)) return(no)
  h <- 0.2 / .partial_sd(d$y, d$V, d$w)[[1L]]
  P <- .gy_walk(at, zero, h * c(rep(1, 15L), 1.2^(1:14)))      # to about 20 sd
  ll <- vapply(P, `[[`, 0, "ll")
  i <- which.max(ll)
  if (i %in% c(1L, length(P))) return(no)
  g <- vapply(P, `[[`, 0, "gy")
  p <- P[[i]]
  go <- function(x) at(x, p$gv + (x - p$gy) * p$dgv)
  o <- stats::optimize(function(x) go(x)$ll %||% -Inf, g[i + c(-1L, 1L)], maximum = TRUE,
                       tol = 1e-4 * h)
  # Newton steps for all of gamma: optimize() finds the maximum to half of the digits only
  s <- .gamma_mip(go(o$maximum)$xi, d, ctl)
  if (!s$conv) return(no)
  list(conv = TRUE, xi = s$xi, iter = s$iter, ll = o$objective)
}

# `start`: gamma of the full sample, for a bootstrap sample
.fit_ml <- function(out, x, xi, pos, control, start) {
  d <- out$d
  boot <- !is.null(start)
  phi <- xi[.idx_theta(d)]
  if (!boot) .ml_check(d, phi)
  out$d$score <- d$score <- .ml_score
  s <- list(conv = FALSE)
  if (length(start) == d$Q + 1L) s <- .gamma_mip(.with_gamma(xi, d, start), d, control)
  if (!s$conv) s <- .ml_solve(d, phi, control)
  if (!s$conv) {
    warning("The likelihood has no maximum: the data do not determine the effect of the ",
            "outcome on response. nmar_weak_ci() gives the values that are possible.",
            call. = FALSE)
    return(out)
  }
  out$converged <- TRUE
  out$iterations <- s$iter
  out$xi <- s$xi
  out$coefficients[] <- s$xi[.idx_gamma(d)][pos]
  out <- .tilt_result(out, pos, x, !boot)
  if (boot) return(out)
  f <- .first_stage(list(d = d, xi = out$xi, nr = out$nr, design = x$des, by_model = TRUE))
  out$curvature <- f$F %||% 0
  if (!isTRUE(out$curvature >= .curvature_min)) {
    warning("Weak identification: E(y | x) is almost linear in the covariates of the response ",
            "model (F = ", signif(out$curvature, 2), "). The estimate is unstable. Use the ",
            "intervals of nmar_weak_ci().", call. = FALSE)
  }
  out
}

# Smallest F of .first_stage() without a warning, see ?method_exptilt.
.curvature_min <- 30

# At gamma_y = 0 the derivative of log O with respect to gamma_y is -E_1(y | z) for a logit
# link. If it is linear in v, gamma_y is not identified there; for a normal outcome with a
# linear mean this holds at every gamma_y.
.ml_check <- function(d, phi) {
  xi <- c(phi, numeric(d$Q + 1L))
  X <- rbind(d$X, d$X0)
  k <- .kernel(xi, d, X, rbind(d$V, d$V0))
  if (!any(d$fam$finite_ip(k$mu, .split(xi, d)$disp, -1e-6 / stats::sd(d$y), d$link$name))) {
    stop("identification = \"model\" is not available for this `family` and `link`: if ",
         "response falls with the outcome, the expected value of 1 / p is infinite.",
         call. = FALSE)
  }
  m <- rowSums(k$W1 * k$Y)
  r <- stats::lm.fit(rbind(d$V, d$V0), m)$residuals
  if (max(abs(r)) > 1e-6 * max(abs(m - mean(m)), 1e-6 * max(abs(m)))) return(invisible())
  stop("not identified: without an instrument, E(y | x) must not be a linear function of the ",
       "covariates of the response model. It is one for a normal outcome with an identity link ",
       "and for categorical covariates with all their interactions. Use another `family` if ",
       "it describes the respondents, or leave a covariate out of the response model.",
       call. = FALSE)
}
