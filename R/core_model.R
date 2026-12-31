# Models, estimating functions and solvers ---------------------------------
#
# model = "sample":      f_S(y | x) from a family (d$fam); d$fam = NULL is the
#                        Gaussian model N(x'beta, sigma^2) with its own code;
#                        f_R prop. to f_S p,  f_0 prop. to f_S (1 - p).
# model = "respondents": f_R(y | z) from a family;
#                        f_S prop. to f_R / p, f_0 prop. to f_R (1 - p) / p.
# Response model: p(y, v) = F(v'gamma_v + gamma_y y + x'dX), where dX holds
# fixed direct effects of covariates excluded from v (0 unless `delta` is given).
#
# Parameter vector xi = (beta [P], dispersion [D], gamma_v [Q], gamma_y).
# Informative sampling: with `informative = TRUE`, d$m (respondents) and d$m0
# (nonrespondents) hold the sampling weights. The models then describe the
# population, and their scores are weighted (pseudo-likelihood). d$m = NULL
# means unweighted scores.
# model = "none":        no outcome model, calibration only (fit.R).
# `d` is the internal design object built by ps_nmar().

.split <- function(xi, d) {
  disp <- xi[d$P + seq_len(d$D)]
  list(beta = xi[seq_len(d$P)], disp = disp,
       sigma = if (d$D == 1L) exp(disp) else NA_real_,
       gV = xi[d$P + d$D + seq_len(d$Q)],
       gy = xi[d$P + d$D + d$Q + 1L])
}

# Part of the response predictor that does not involve y, for rows of X, V.
.vg <- function(s, d, X = d$X, V = d$V) {
  out <- drop(V %*% s$gV)
  if (is.null(d$dX)) out else out + drop(X %*% d$dX)
}

.cb <- function(l) unname(do.call(cbind, l))

.mw <- function(d) if (is.null(d$m)) 1 else d$m

.idx_theta <- function(d) seq_len(d$P + d$D)
.idx_gamma <- function(d) d$P + d$D + seq_len(d$Q + 1L)

# Nodes and normalised weights of f_R (W1) and f_0 (W0) for each row of X, V,
# marginal response probability pi(z) and lodds = log{(1 - pi) / pi}.
.kernel <- function(xi, d, X = d$X, V = d$V) {
  s <- .split(xi, d)
  lin <- drop(X %*% s$beta)
  vg <- .vg(s, d, X, V)
  n <- length(lin)
  if (d$model == "sample") {
    if (is.null(d$fam)) {
      mu <- lin
      Y <- outer(mu, s$sigma * d$gh$z, `+`)
      om <- matrix(d$gh$w, n, length(d$gh$w), byrow = TRUE)
    } else {
      mu <- d$fam$linkinv(lin)
      nd <- d$fam$nodes(mu, s$disp, 0)
      Y <- nd$Y
      om <- nd$om
    }
    E <- vg + s$gy * Y
    W1 <- om * d$link$p(E)
    W0 <- om * d$link$q(E)
    t1 <- rowSums(W1)
    t0 <- rowSums(W0)
    return(list(mu = mu, eta = lin, Y = Y, E = E, W1 = W1 / t1, W0 = W0 / t0,
                pi = t1 / (t1 + t0), lodds = log(t0) - log(t1)))
  }
  mu <- d$fam$linkinv(lin)
  nd <- d$fam$nodes(mu, s$disp, s$gy)
  E <- vg + s$gy * nd$Y
  L <- d$link$lo(E) + log(nd$om)
  top <- .rmax(L)
  W0 <- exp(L - top)
  t0 <- rowSums(W0)
  lodds <- log(t0) + top
  bad <- !d$fam$finite_ip(mu, s$disp, s$gy, d$link$name)
  if (any(bad)) lodds[bad] <- NA_real_
  list(mu = mu, eta = lin, Y = nd$Y, E = E, W1 = nd$om / rowSums(nd$om),
       W0 = W0 / t0, pi = stats::plogis(-lodds), lodds = lodds)
}

.pi_marg <- function(xi, d, X = d$X, V = d$V) .kernel(xi, d, X, V)$pi

# p(y_i, v_i) at the observed outcomes, and its linear predictor.
.eta_obs <- function(xi, d) {
  s <- .split(xi, d)
  .vg(s, d) + s$gy * d$y
}
.p_obs <- function(xi, d) d$link$p(.eta_obs(xi, d))

# Respondents' log-likelihood of the sample-model route (eq. 12 / 14).
.ll_resp <- function(xi, d) {
  s <- .split(xi, d)
  k <- .kernel(xi, d)
  lf <- if (is.null(d$fam)) stats::dnorm(d$y, k$mu, s$sigma, log = TRUE) else
    d$fam$logf(d$y, k$mu, s$disp)
  sum(d$link$logp(.eta_obs(xi, d)) + lf - log(k$pi))
}

# Unit-level scores for the outcome-model parameters. Sample route: eq.
# (15a)-(15b); respondents' route: scores of the GLM f_R.
.scores_theta <- function(xi, d) {
  if (d$model == "none") return(matrix(0, length(d$y), 0L))
  s <- .split(xi, d)
  if (d$model == "respondents") {
    lin <- drop(d$X %*% s$beta)
    mu <- d$fam$linkinv(lin)
    out <- d$X * d$fam$kb(d$y, mu, lin, s$disp)
    if (d$D) out <- cbind(out, .cb(d$fam$kd(d$y, mu, lin, s$disp)))
    return(out * .mw(d))
  }
  k <- .kernel(xi, d)
  if (!is.null(d$fam)) {                         # score of f_S minus its mean under f_R
    m1 <- function(K) rowSums(k$W1 * K)
    out <- d$X * (d$fam$kb(d$y, k$mu, k$eta, s$disp) -
                    m1(d$fam$kb(k$Y, k$mu, k$eta, s$disp)))
    if (d$D) out <- cbind(out, .cb(d$fam$kd(d$y, k$mu, k$eta, s$disp)) -
                            .cb(lapply(d$fam$kd(k$Y, k$mu, k$eta, s$disp), m1)))
    return(out * .mw(d))
  }
  e <- k$Y - k$mu
  cbind(d$X * ((d$y - k$mu - rowSums(k$W1 * e)) / s$sigma^2),
        ((d$y - k$mu)^2 - rowSums(k$W1 * e^2)) / s$sigma^2) * .mw(d)
}

# Likelihood scores for gamma (eq. 16), used only by method = "mle".
.scores_gamma <- function(xi, d) {
  k <- .kernel(xi, d)
  ro <- d$link$r1(.eta_obs(xi, d))
  Rn <- k$W1 * d$link$r1(k$E)
  cbind(d$V * (ro - rowSums(Rn)), d$y * ro - rowSums(Rn * k$Y))
}

.scores_resp <- function(xi, d, which = c("all", "theta")) {
  which <- match.arg(which)
  if (which == "theta") return(.scores_theta(xi, d))
  cbind(.scores_theta(xi, d), .scores_gamma(xi, d))
}

# ---- Calibration equations (18a)-(18b) and Chang-Kott equations (19) -----

# Calibration variables: c_i = (v_i, xtilde_i'betatilde) for (18a)-(18b), all
# variables with known totals for Chang-Kott.
.cal_cmat <- function(xi, d, X = d$X, V = d$V) {
  if (d$method == "chang_kott") return(d$Cmat)
  b <- .split(xi, d)$beta[d$xt_idx]
  cbind(V, drop(X[, d$xt_idx, drop = FALSE] %*% b))
}

.cal_tot <- function(xi, d) {
  if (d$method == "chang_kott") return(d$Ctot)
  c(d$Vtot, sum(.split(xi, d)$beta[d$xt_idx] * d$Xt_tot))
}

.a_obs <- function(xi, d) d$w * d$link$ip(.eta_obs(xi, d))      # w / p

.h_cal <- function(xi, d) {
  drop(crossprod(.cal_cmat(xi, d), .a_obs(xi, d))) - .cal_tot(xi, d)
}

# d h / d gamma' = - sum_R w F' / F^2 c_i (v_i', y_i).
.h_jac_gamma <- function(xi, d, cmat = .cal_cmat(xi, d)) {
  eo <- .eta_obs(xi, d)
  -crossprod(cmat * (d$w * d$link$ip(eo) * d$link$r1(eo)), cbind(d$V, d$y))
}

# Poisson two-phase variance of sum_R w_i c_i / p_i minus the totals. With
# totals of the sample, other estimated totals or an ignored sampling fraction
# (u = 0) the variance of the totals and the fixed sample size are included;
# empirical likelihood keeps the form implied by its objective.
.ck_vmat <- function(xi, d) {
  a <- .a_obs(xi, d)
  C <- .cal_cmat(xi, d)
  if (isTRUE(d$el) && !is.null(d$el_n0)) {
    return(crossprod(C * a) - tcrossprod(colSums(C * a)) / (length(a) + d$el_n0))
  }
  if (isTRUE(d$el) || (is.null(d$own) && is.null(d$TV) && .u(d) == 1)) {
    return(crossprod(C * pmax(a * (a - 1), 0), C))
  }
  Co <- .cal_own(xi, d)
  V <- .two_phase(C, Co, a, d$w, .u(d))
  Bbb <- if (is.null(d$Bbb)) 0 else if (is.na(d$Bbb)) sum(.bfac(d$w, d) * a / d$w) else d$Bbb
  if (Bbb > 1e-8 * length(a)) {
    b <- colSums((if (is.null(Co)) C else C - Co) * (a * .bfac(d$w, d)))
    V <- V - tcrossprod(b) / Bbb
  }
  Vt <- .tv(d, .cal_names(d))
  if (is.null(Vt)) V else V + Vt[-1L, -1L]
}

# ---- Mean-score (missing information principle) equations for gamma ------
# sum_R F'/F u_i(y_i) - sum_{R^c} E_0{F' / (1 - F) u_i(Y) | z_i} = 0.
# d$score: other equations for gamma of the same kind (method_exptilt.R), a list of
# functions q and jac with the arguments and values of .q_mip() and .jac_mip().
.q_mip <- function(xi, d) {
  if (!is.null(d$score)) return(d$score$q(xi, d))
  r1 <- d$link$r1(.eta_obs(xi, d))
  k <- .kernel_Rc(xi, d)
  m0 <- if (is.null(d$m0)) 1 else d$m0
  list(R = cbind(d$V * r1, d$y * r1) * .mw(d),
       Rc = -cbind(d$V0 * k$b0, k$b1) * m0)
}

# Kernel of the nonrespondents with r0 = F' / (1 - F), B = W0 r0 and its moments b0 and
# b1. The equations and their Jacobian are needed at the same xi: with an environment
# d$memo, set by a solver for its own `d`, the last kernel is kept.
.kernel_Rc <- function(xi, d) {
  if (!is.null(d$memo) && identical(d$memo$xi, xi)) return(d$memo$k)
  k <- .kernel(xi, d, d$X0, d$V0)
  k$r0 <- d$link$r0(k$E)
  k$B <- k$W0 * k$r0
  k$b0 <- rowSums(k$B)
  k$b1 <- rowSums(k$B * k$Y)
  if (!is.null(d$memo)) {
    d$memo$xi <- xi
    d$memo$k <- k
  }
  k
}

# sum_i of u_i u_i' weighted, for u_i = (v_i, Y) and row moments
# m0 = E(A), m1 = E(A Y), m2 = E(A Y^2).
.uu <- function(V, m0, m1, m2) {
  vy <- crossprod(V, m1)
  rbind(cbind(crossprod(V * m0, V), vy), c(vy, sum(m2)))
}

# Jacobian with respect to gamma from the means k under f_0, one element per nonrespondent:
# b0, b1 = E_0(r0 Y^j), l0, l1 = E_0(lam Y^j), D0, D1, D2 = E_0{(r0' + r0 lam) Y^j}, where
# lam = -(r0 + r1) is the derivative of log O.
.jac_moments <- function(xi, d, k) {
  V <- d$V0
  m0 <- if (is.null(d$m0)) rep(1, length(k$b0)) else d$m0
  # Cov_0{r0 u, lam u} + E_0(r0' u u')
  J <- .uu(V, m0 * k$D0, m0 * k$D1, m0 * k$D2)
  J <- J - rbind(cbind(crossprod(V * (m0 * k$b0 * k$l0), V), crossprod(V, m0 * k$b0 * k$l1)),
                 c(crossprod(V, m0 * k$b1 * k$l0), sum(m0 * k$b1 * k$l1)))
  d1 <- d$link$d1(.eta_obs(xi, d)) * .mw(d)
  unname(.uu(d$V, d1, d1 * d$y, d1 * d$y^2) - J)
}

# Jacobian of the mean-score equations. Expectations are differentiated through
# the density: d E_0(q) = E_0(dq) + Cov_0(q, d log f_0*).
.jac_mip <- function(xi, d, gamma_only = FALSE) {
  if (!is.null(d$score)) return(d$score$jac(xi, d, gamma_only))
  s <- .split(xi, d)
  k <- .kernel_Rc(xi, d)
  V <- d$V0
  B <- k$B
  b0 <- k$b0
  b1 <- k$b1
  if (d$link$name == "logit") {                  # lam = -1, d0 = r0 (1 - r0)
    l0 <- rep(-1, length(b0))
    l1 <- -rowSums(k$W0 * k$Y)
    D <- -B * k$r0
  } else {
    lam <- -(k$r0 + d$link$r1(k$E))
    L <- k$W0 * lam
    l0 <- rowSums(L)
    l1 <- rowSums(L * k$Y)
    D <- k$W0 * d$link$d0(k$E) + B * lam
  }
  DY <- D * k$Y
  m0 <- if (is.null(d$m0)) rep(1, length(b0)) else d$m0
  Jg <- .jac_moments(xi, d, list(b0 = b0, b1 = b1, l0 = l0, l1 = l1, D0 = rowSums(D),
                                 D1 = rowSums(DY), D2 = rowSums(DY * k$Y)))
  if (gamma_only) return(Jg)
  cv <- function(K) {                       # Cov_0(r0, K), Cov_0(r0 Y, K)
    m <- rowSums(k$W0 * K)
    m0 * cbind(rowSums(B * K) - b0 * m, rowSums(B * k$Y * K) - b1 * m)
  }
  cb <- cv(d$fam$kb(k$Y, k$mu, k$eta, s$disp))
  Jt <- rbind(crossprod(V, d$X0 * cb[, 1L]), crossprod(cb[, 2L], d$X0))
  if (d$D) {
    for (K in d$fam$kd(k$Y, k$mu, k$eta, s$disp)) {
      cd <- cv(K)
      Jt <- cbind(Jt, c(crossprod(V, cd[, 1L]), sum(cd[, 2L])))
    }
  }
  unname(cbind(-Jt, Jg))
}

# Symmetric matrix with blocks J, b and the matrix of f(dd[[i]][[j]]).
.bord <- function(J, b, dd, f) {
  D <- length(dd)
  dm <- matrix(0, D, D)
  for (i in seq_len(D)) for (j in seq_len(D)) dm[i, j] <- f(dd[[i]][[j]])
  rbind(cbind(J, b), cbind(t(b), dm))
}

# Jacobian of the GLM scores of f_R (respondents' route); f_R is free of gamma.
.jac_glm <- function(xi, d) {
  s <- .split(xi, d)
  lin <- drop(d$X %*% s$beta)
  k <- d$fam$dk(d$y, d$fam$linkinv(lin), lin, s$disp)
  m <- .mw(d)
  J <- crossprod(d$X * (m * k$bb), d$X)
  if (d$D) {
    J <- .bord(J, crossprod(d$X, m * .cb(k$bd)), k$dd, function(z) sum(m * z))
  }
  unname(cbind(J, matrix(0, nrow(J), d$Q + 1L)))
}

# d^2 l / d gamma d gamma' of the respondents' likelihood (method = "mle").
.jac_gamma_ll <- function(xi, d) {
  k <- .kernel(xi, d)
  d1 <- d$link$d1(.eta_obs(xi, d))
  r <- d$link$r1(k$E)
  A <- k$W1 * r
  a0 <- rowSums(A)
  a1 <- rowSums(A * k$Y)
  D <- k$W1 * d$link$d1(k$E) + A * r
  .uu(d$V, d1 - rowSums(D) + a0^2, d1 * d$y - rowSums(D * k$Y) + a0 * a1,
      d1 * d$y^2 - rowSums(D * k$Y^2) + a1^2)
}

# ---- theta-step of the sample-model route --------------------------------
# Given gamma, f_R(y | z) is an exponential family with natural parameters
# (beta / sigma^2, 1 / (2 sigma^2)) and statistics (x y, -y^2), so the
# respondents' log-likelihood is concave and Newton's method uses the exact
# Hessian - sum_i Var_R(statistics | z_i).
.theta_newton <- function(xi, d, tol = 1e-12, maxit = 100L) {
  s <- .split(xi, d)
  X <- d$X
  P <- d$P
  one <- which(colSums(X != 1) == 0)[1L]
  c0 <- if (is.na(one)) 0 else mean(d$y)          # centring needs a constant
  yc <- d$y - c0
  vg <- .vg(s, d)
  b <- s$beta
  if (!is.na(one)) b[one] <- b[one] - c0
  q <- c(b / s$sigma^2, 1 / (2 * s$sigma^2))
  r <- length(yc)
  mw <- if (is.null(d$m)) rep(1, r) else d$m / mean(d$m)
  ev <- function(q) {
    b2 <- q[P + 1L]
    if (!is.finite(b2) || b2 <= 0) return(NULL)
    s2 <- 1 / (2 * b2)
    et <- drop(X %*% q[seq_len(P)])
    mu <- et * s2
    Yc <- outer(mu, sqrt(s2) * d$gh$z, `+`)
    W <- d$link$p(vg + s$gy * (Yc + c0)) * rep(d$gh$w, each = r)
    pim <- rowSums(W)
    ll <- sum(mw * (et * yc - b2 * yc^2 - et * mu / 2 - log(s2) / 2 - log(pim)))
    if (!is.finite(ll)) return(NULL)
    W <- W / pim
    m1 <- rowSums(W * Yc)
    e <- Yc - m1                                  # central moments
    v <- rowSums(W * e^2)
    t3 <- rowSums(W * e^3)
    t4 <- rowSums(W * e^4)
    c12 <- t3 + 2 * m1 * v                        # Cov(Y, Y^2)
    v22 <- t4 - v^2 + 4 * m1 * t3 + 4 * m1^2 * v  # Var(Y^2)
    H12 <- -crossprod(X, mw * c12)
    list(ll = ll, g = c(crossprod(X, mw * (yc - m1)), -sum(mw * (yc^2 - v - m1^2))),
         gs = c(crossprod(abs(X), mw * abs(yc - m1)),
                sum(mw * abs(yc^2 - v - m1^2))),
         H = rbind(cbind(crossprod(X * (mw * v), X), H12), c(H12, sum(mw * v22))))
  }
  cur <- ev(q)
  if (is.null(cur)) return(list(xi = xi, conv = FALSE, iter = 0L))
  conv <- FALSE
  for (it in seq_len(maxit)) {
    if (max(abs(cur$g) / pmax(cur$gs, 1e-300)) < tol) {
      conv <- TRUE
      break
    }
    st <- .solve_eq(cur$H, cur$g, tol = 1e-15)
    if (is.null(st)) break
    st <- drop(st)
    dec <- sum(st * cur$g)
    if (!is.finite(dec) || dec < 0) break
    lam <- 1
    repeat {
      nw <- ev(q + lam * st)
      if (!is.null(nw) &&
          nw$ll >= cur$ll + 1e-4 * lam * dec - 1e-11 * (abs(cur$ll) + r)) break
      lam <- lam / 2
      if (lam < 1e-10) break
    }
    if (lam < 1e-10) break
    q <- q + lam * st
    cur <- nw
    if (dec < 1e-24 * r) {
      conv <- TRUE
      break
    }
  }
  s2 <- 1 / (2 * q[P + 1L])
  b <- q[seq_len(P)] * s2
  if (!is.na(one)) b[one] <- b[one] + c0
  xi[.idx_theta(d)] <- c(b, log(s2) / 2)
  list(xi = xi, conv = conv, iter = it)
}

# The same step for other families: scoring on the respondents' log-likelihood
# given gamma with the matrix sum_i Var_R(K | z_i), K = d log f_S / d theta. It is
# positive definite, and equal to the negative Hessian for canonical links of
# exponential families, for which the log-likelihood is concave.
.theta_ml <- function(xi, d, tol = 1e-10, maxit = 100L) {
  it0 <- .idx_theta(d)
  m <- .mw(d)
  ld <- function(x) {
    v <- tryCatch(suppressWarnings({
      s <- .split(x, d)
      k <- .kernel(x, d)
      sum(m * (d$fam$logf(d$y, k$mu, s$disp) - log(k$pi)))
    }), error = function(e) NA_real_)
    if (is.finite(v)) v else -Inf
  }
  cur <- ld(xi)
  if (!is.finite(cur)) return(list(xi = xi, conv = FALSE, iter = 0L))
  conv <- FALSE
  for (it in seq_len(maxit)) {
    S <- .scores_theta(xi, d)
    g <- colSums(S)
    if (max(abs(g) / (colSums(abs(S)) + 1e-300)) < tol) {
      conv <- TRUE
      break
    }
    H <- -.jac_theta_fam(xi, d, FALSE)[, it0, drop = FALSE]
    H <- (H + t(H)) / 2
    sc <- 1 / sqrt(pmax(abs(diag(H)), 1e-300))
    e <- eigen(H * tcrossprod(sc), symmetric = TRUE)
    ev <- pmax(abs(e$values), 1e-6 * max(abs(e$values)))
    st <- drop(e$vectors %*% (crossprod(e$vectors, g * sc) / ev)) * sc
    dec <- sum(st * g)
    lam <- 1
    repeat {
      x <- xi
      x[it0] <- xi[it0] + lam * st
      nw <- ld(x)
      if (nw >= cur + 1e-4 * lam * dec - 1e-11 * (abs(cur) + length(d$y))) break
      lam <- lam / 2
      if (lam < 1e-10) break
    }
    if (lam < 1e-10) {
      conv <- max(abs(g) / (colSums(abs(S)) + 1e-300)) < 1e-6
      break
    }
    xi <- x
    cur <- nw
  }
  list(xi = xi, conv = conv, iter = it)
}

# Jacobian of sum_R s_theta for any family in the sample route. With
# K = d log f_S / d theta: d E_R(K) = E_R(dK) + Cov_R(K, d log f_R*), where
# d log f_R* is K for theta and rho_1 u for gamma.
# exact = FALSE: without the terms in dK.
.jac_theta_fam <- function(xi, d, exact = TRUE) {
  s <- .split(xi, d)
  k <- .kernel(xi, d)
  m <- .mw(d)
  if (length(m) == 1L) m <- rep(m, length(d$y))
  W <- k$W1
  m1 <- function(A) rowSums(W * A)
  Ks <- c(list(d$fam$kb(k$Y, k$mu, k$eta, s$disp)),
          d$fam$kd(k$Y, k$mu, k$eta, s$disp))
  E <- lapply(Ks, m1)
  cv <- function(i, B, b) m1(Ks[[i]] * B) - E[[i]] * b
  jd <- seq_len(d$D)
  z <- list(bb = 0, bd = rep(list(0), d$D), dd = rep(list(rep(list(0), d$D)), d$D))
  dy <- if (exact) d$fam$dk(d$y, k$mu, k$eta, s$disp) else z
  dn <- if (exact) d$fam$dk(k$Y, k$mu, k$eta, s$disp) else z
  m1 <- function(A) if (length(A) == 1L) A else rowSums(W * A)
  J <- crossprod(d$X * (m * (dy$bb - m1(dn$bb) - cv(1L, Ks[[1L]], E[[1L]]))), d$X)
  if (d$D) {
    b <- crossprod(d$X, .cb(lapply(jd, function(j)
      m * (dy$bd[[j]] - m1(dn$bd[[j]]) - cv(1L, Ks[[j + 1L]], E[[j + 1L]])))))
    dd <- lapply(jd, function(i) lapply(jd, function(j)
      dy$dd[[i]][[j]] - m1(dn$dd[[i]][[j]]) - cv(i + 1L, Ks[[j + 1L]], E[[j + 1L]])))
    J <- .bord(J, b, dd, function(z) sum(m * z))
  }
  r1 <- d$link$r1(k$E)
  e0 <- m1(r1)
  e1 <- m1(r1 * k$Y)
  Jg <- lapply(seq_along(Ks), function(i) {
    c0 <- m * cv(i, r1, e0)
    c1 <- m * cv(i, r1 * k$Y, e1)
    if (i == 1L) cbind(crossprod(d$X, d$V * c0), crossprod(d$X, c1)) else
      c(crossprod(d$V, c0), sum(c1))
  })
  unname(cbind(J, -do.call(rbind, Jg)))
}

# Analytic Jacobian of sum_R s_theta (sample route) with respect to xi.
.jac_theta <- function(xi, d) {
  if (!is.null(d$fam)) return(.jac_theta_fam(xi, d))
  s <- .split(xi, d)
  X <- d$X
  V <- d$V
  s2 <- s$sigma^2
  k <- .kernel(xi, d)
  mu <- k$mu
  E <- k$Y - mu
  W <- k$W1
  A <- W * d$link$r1(k$E)
  e1 <- rowSums(W * E)
  e2 <- rowSums(W * E^2)
  e3 <- rowSums(W * E^3)
  e4 <- rowSums(W * E^4)
  g0 <- rowSums(A)
  g1 <- rowSums(A * E)
  g2 <- rowSums(A * E^2)
  g3 <- rowSums(A * E^3)
  r1 <- d$y - mu - e1
  r2 <- (d$y - mu)^2 - e2
  m1v <- g1 - e1 * g0
  m1y <- g2 + mu * g1 - e1 * (g1 + mu * g0)
  m2v <- g2 - e2 * g0
  m2y <- g3 + mu * g2 - e2 * (g1 + mu * g0)
  m <- .mw(d)
  Jb <- cbind(-crossprod(X * (m * (e2 - e1^2) / s2^2), X),
              crossprod(X, m * (-(e3 - e1 * e2) / s2^2 - 2 * r1 / s2)),
              -crossprod(X * (m * m1v / s2), V),
              -crossprod(X, m * m1y / s2))
  Jt <- c(crossprod(X, m * (-2 * (d$y - mu) + 2 * e1 - (e3 - e1 * e2) / s2) / s2),
          sum(m * (-(e4 - e2^2) / s2^2 - 2 * r2 / s2)),
          -crossprod(V, m * m2v / s2),
          -sum(m * m2y) / s2)
  unname(rbind(Jb, Jt))
}

# d h / d theta' for (18a)-(18b): only the last row, only betatilde.
.h_jac_theta <- function(xi, d) {
  out <- matrix(0, d$Q + 1L, d$P + d$D)
  out[d$Q + 1L, d$xt_idx] <-
    colSums(d$X[, d$xt_idx, drop = FALSE] * .a_obs(xi, d)) - d$Xt_tot
  out
}

# ---- Stacked system ------------------------------------------------------

.U_stack <- function(xi, d, M = NULL) {
  S <- colSums(.scores_theta(xi, d))
  G <- switch(d$method,
    calibration = .h_cal(xi, d),
    chang_kott = drop(M %*% .h_cal(xi, d)),
    mle = colSums(.scores_gamma(xi, d)),
    mip = {
      q <- .q_mip(xi, d)
      colSums(q$R) + colSums(q$Rc)
    })
  c(S, G)
}

# Derivative A of the stacked system.
.A_stack <- function(xi, d, M = NULL) {
  it <- .idx_theta(d)
  ig <- .idx_gamma(d)
  St <- switch(d$model, sample = .jac_theta(xi, d), respondents = .jac_glm(xi, d))
  G <- switch(d$method,
    calibration = cbind(.h_jac_theta(xi, d), .h_jac_gamma(xi, d)),
    chang_kott = cbind(matrix(0, length(ig), length(it)),
                       M %*% .h_jac_gamma(xi, d)),
    mle = cbind(t(St[, ig, drop = FALSE]), .jac_gamma_ll(xi, d)),
    mip = .jac_mip(xi, d))
  unname(rbind(St, G))
}

# Chang-Kott weighting matrix M = H' V^{-1}, V the variance of the
# calibration totals (Poisson, or `vfun` for complex designs). d$M: a given
# matrix instead (method_calib.R).
.ck_M <- function(xi, d, vfun = .ck_vmat) {
  if (!is.null(d$M)) return(d$M)
  crossprod(.h_jac_gamma(xi, d), .solve_safe(vfun(xi, d), diag(ncol(d$Cmat))))
}

# ---- Solvers for gamma ---------------------------------------------------

.gamma_scale <- function(xi, d) {
  C <- abs(.cal_cmat(xi, d))
  colSums(C) * d$N / nrow(C) + abs(.cal_tot(xi, d)) + 1e-300
}

.with_gamma <- function(xi, d, g) {
  xi[.idx_gamma(d)] <- g
  xi
}

# Solve (18a)-(18b) for gamma at fixed theta.
.gamma_step <- function(xi, d, ctl) {
  fn <- function(g) .h_cal(.with_gamma(xi, d, g), d)
  jac <- function(g) .h_jac_gamma(.with_gamma(xi, d, g), d)
  sol <- .newton(fn, jac, xi[.idx_gamma(d)], scale = .gamma_scale(xi, d),
                 tol = ctl$tol, maxit = ctl$maxit)
  list(xi = .with_gamma(xi, d, sol$par), conv = sol$conv, iter = sol$iter)
}

# Chang-Kott Gauss-Newton iterations (eq. 19), V updated at each step.
.gamma_ck <- function(xi, d, ctl, vfun = .ck_vmat) {
  ig <- .idx_gamma(d)
  g <- xi[ig]
  typ <- d$typ[ig]
  conv <- FALSE
  for (it in seq_len(ctl$maxit)) {
    x <- .with_gamma(xi, d, g)
    h <- .h_cal(x, d)
    H <- .h_jac_gamma(x, d)
    V <- vfun(x, d)
    if (any(!is.finite(h)) || any(!is.finite(H)) || any(!is.finite(V))) break
    Vi <- .solve_safe(V, diag(length(h)))
    st <- .solve_eq(crossprod(H, Vi %*% H), -crossprod(H, Vi %*% h))
    if (is.null(st)) break
    st <- drop(st)
    q0 <- sum(h * (Vi %*% h))
    lam <- 1
    repeat {
      hn <- .h_cal(.with_gamma(xi, d, g + lam * st), d)
      qn <- sum(hn * (Vi %*% hn))
      if (is.finite(qn) && qn <= q0 * (1 + 1e-12) + 1e-20) break
      lam <- lam / 2
      if (lam < 1e-10) break
    }
    if (lam < 1e-10) {
      conv <- max(abs(st) / pmax(abs(g), typ)) < 1e-6
      break
    }
    g <- g + lam * st
    if (max(abs(lam * st) / pmax(abs(g), typ)) < 1e-9) {
      conv <- TRUE
      break
    }
  }
  list(xi = .with_gamma(xi, d, g), conv = conv, iter = it)
}

# Mean-score equations for gamma at fixed phi.
.gamma_mip <- function(xi, d, ctl) {
  d$memo <- new.env(parent = emptyenv())
  ig <- .idx_gamma(d)
  fn <- function(g) {
    q <- .q_mip(.with_gamma(xi, d, g), d)
    colSums(q$R) + colSums(q$Rc)
  }
  n <- nrow(d$X) + nrow(d$X0)
  m0 <- if (is.null(d$m0)) 1 else d$m0
  sc <- c(colSums(abs(d$V) * .mw(d)) + colSums(abs(d$V0) * m0),
          sum(abs(d$y) * .mw(d)) * n / length(d$y))
  jac <- function(g) .jac_mip(.with_gamma(xi, d, g), d, gamma_only = TRUE)
  sol <- .newton(fn, jac, xi[ig], scale = sc, tol = ctl$tol, maxit = ctl$maxit)
  if (sol$conv) {
    # The equations can also vanish as |gamma_y| grows. At a solution the next
    # Newton step is about 0, at infinity it is not.
    st <- .solve_eq(jac(sol$par), fn(sol$par))
    typ <- 1 / pmax(sqrt(colMeans(cbind(d$V, d$y)^2)), 1e-300)
    sol$conv <- !is.null(st) && all(abs(st) < 1e-4 * pmax(abs(sol$par), typ))
  }
  list(xi = .with_gamma(xi, d, sol$par), conv = sol$conv, iter = sol$iter)
}

.theta_step <- function(xi, d, ...) {
  if (is.null(d$fam)) .theta_newton(xi, d, ...) else .theta_ml(xi, d, ...)
}

# ---- Main fitting routine ------------------------------------------------

.fit_once <- function(d, ctl, xi) {
  gck <- function() {
    gs <- .gamma_ck(xi, d, ctl)
    if (!isTRUE(d$el)) return(gs)
    e <- .gamma_el(gs$xi, d, ctl)
    if (!e$conv && !gs$conv) e <- .gamma_el(xi, d, ctl)
    e
  }
  if (d$model == "respondents") {
    gs <- if (d$method == "mip") .gamma_mip(xi, d, ctl) else gck()
    return(list(xi = gs$xi, converged = gs$conv, iterations = gs$iter))
  }
  if (d$method == "chang_kott") {
    gs <- gck()
    if (!gs$conv) return(list(xi = gs$xi, converged = FALSE, iterations = gs$iter))
    th <- .theta_step(gs$xi, d, maxit = ctl$maxit)
    return(list(xi = th$xi, converged = th$conv, iterations = gs$iter))
  }
  if (d$method == "calibration") {
    # A few alternating steps (Section 3.4), then joint Newton (eq. B1).
    for (it in seq_len(ctl$maxit)) {
      old <- xi
      gs <- .gamma_step(xi, d, ctl)
      if (!gs$conv) return(list(xi = gs$xi, converged = FALSE, iterations = it))
      th <- .theta_step(gs$xi, d, tol = 1e-6, maxit = ctl$maxit)
      xi <- th$xi
      if (max(abs(xi - old) / pmax(abs(old), d$typ)) < 1e-2) break
    }
    sc <- c(colSums(abs(.scores_theta(xi, d))), .gamma_scale(xi, d))
    sol <- .newton(function(x) .U_stack(x, d), function(x) .A_stack(x, d), xi,
                   scale = sc, tol = ctl$tol, maxit = ctl$maxit)
    return(list(xi = sol$par, converged = sol$conv, iterations = it))
  }
  .fit_mle(d, ctl, xi)
}

# Full respondents' likelihood (diagnostic use): BFGS and Newton from several
# starting values of gamma_y; the highest maximum found is returned.
.fit_mle <- function(d, ctl, start) {
  ig <- .idx_gamma(d)
  jy <- ig[length(ig)]
  s <- .split(start, d)
  fn <- function(z) {
    v <- -.ll_resp(z * d$typ, d)
    if (is.finite(v)) v else 1e300
  }
  gr <- function(z) -colSums(.scores_resp(z * d$typ, d)) * d$typ
  one <- function(x0) {
    o <- tryCatch(stats::optim(x0 / d$typ, fn, gr, method = "BFGS",
                               control = list(maxit = 5000L, reltol = 1e-14)),
                  error = function(e) NULL)
    if (is.null(o)) return(NULL)
    xi <- o$par * d$typ
    sc <- colSums(abs(.scores_resp(xi, d)))
    sol <- .newton(function(x) colSums(.scores_resp(x, d)),
                   function(x) .A_stack(x, d), xi, scale = sc, tol = ctl$tol,
                   maxit = ctl$maxit)
    if (sol$conv && isTRUE(.ll_resp(sol$par, d) >= .ll_resp(xi, d) - 1e-8)) {
      xi <- sol$par
    }
    list(xi = xi, ll = .ll_resp(xi, d), iterations = o$counts[[1L]],
         converged = isTRUE(max(abs(colSums(.scores_resp(xi, d))) / sc) < 1e-7))
  }
  starts <- list(start)
  if (ctl$multistart) {
    for (g in c(-4, -2, -1, 1, 2, 4) / s$sigma * 0.4) {
      x <- start
      x[jy] <- g
      x[ig[1L]] <- s$gV[1L] + (s$gy - g) * mean(d$y)
      starts <- c(starts, list(x))
    }
  }
  f <- lapply(starts, one)
  f <- f[vapply(f, function(z) !is.null(z) && z$converged, TRUE)]
  if (!length(f)) return(list(xi = start, converged = FALSE, iterations = 0L))
  best <- f[[which.max(vapply(f, `[[`, 0, "ll"))]]
  if (d$link$name == "logit" && !is.null(d$sign_gy) && d$sign_gy != 0 &&
      sign(best$xi[jy]) == -d$sign_gy) best$xi <- .mirror(best$xi, d)
  best
}

# For the logit link F(e) = exp(e) F(-e), so that
#   F(e) phi(y; mu, s) is proportional in y to F(-e) phi(y; mu + gamma_y s^2, s):
# (beta_0, gamma) and (beta_0 + gamma_y s^2, -gamma) give the same f_R(y | z).
.mirror <- function(xi, d) {
  one <- which(colSums(d$X != 1) == 0)[1L]
  if (is.na(one)) return(xi)
  s <- .split(xi, d)
  xi[one] <- xi[one] + s$gy * s$sigma^2
  xi[.idx_gamma(d)] <- -xi[.idx_gamma(d)]
  xi
}

# Respondents' mean of the fixed part x'dX of the response predictor.
.mean_off <- function(d) if (is.null(d$dX)) 0 else mean(drop(d$X %*% d$dX))

.fit_core <- function(d, ctl, start) {
  if (d$model == "respondents") {
    f <- d$fam$fit(d$X, d$y, d$m)
    start[.idx_theta(d)] <- f$phi
    if (!f$conv) {
      return(list(xi = start, converged = FALSE, iterations = 0L,
                  reason = if (f$separation) "separation in the outcome model" else
                    "the outcome model did not converge"))
    }
  }
  best <- .fit_once(d, ctl, start)
  if (!best$converged && ctl$multistart && d$method != "mle") {
    ig <- .idx_gamma(d)
    rr <- min(max(sum(d$w) / d$N, 0.01), 0.99)
    sy <- stats::sd(d$y)
    for (g in c(-0.5, 0.5, -1, 1, -2, 2) / sy) {
      st <- start
      st[ig] <- c(d$link$linkfun(rr) - g * mean(d$y) - .mean_off(d),
                  rep(0, d$Q - 1L), g)
      new <- .fit_once(d, ctl, st)
      if (new$converged) return(new)
    }
  }
  best
}
