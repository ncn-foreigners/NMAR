# Empirical likelihood for over-identified calibration equations -----------
#
# With a_i = w_i / p_i(gamma), the calibration factors k_i > 0 minimise
#   sum_R b_i (k_i - 1 - log k_i),  b_i = a_i / (a_i - 1),
# subject to sum_R a_i k_i c_i = T. The solution is
#   k_i = 1 / {1 + (a_i - 1) lambda'c_i}, with dual
#   D(lambda, gamma) = sum_R a_i t_i L{(a_i - 1) t_i} - lambda'T,
#   t_i = lambda'c_i,  L(x) = log(1 + x) / x.
# gamma minimises P(gamma) = max_lambda D. The weights b_i make the Hessian of
# D at lambda = 0 equal to minus the Poisson two-phase variance of the totals,
# so that 2 P(gamma) = h'V^{-1}h to first order, as in the Chang-Kott equations.
#
# That is the variance if only response is random. If d$el_n0 is given, the number
# of nonrespondents n0, the n = n_R + n0 units are a random sample from the
# population: the likelihood is that of the n contributions R_i a_i c_i - e, e = T/n,
#   D(lambda, gamma) = sum_R log(1 + a_i t_i - lambda'e) + n0 log(1 - lambda'e),
#   k_i = 1 / (1 + a_i t_i - lambda'e),
# and the variance is sum_R a_i^2 c_i c_i' - n e e'. With w = 1 and known population
# means this is the likelihood of Qin, Leung and Shao (2002).

# L(x) and its first two derivatives.
.el_L <- function(x) {
  s <- abs(x) < 1e-2
  l <- log1p(x)
  k <- 1 / (1 + x)
  z <- ifelse(s, 1, x)
  L0 <- l / z
  L1 <- (k - L0) / z
  L2 <- (-k^2 - 2 * L1) / z
  if (any(s)) {
    u <- x[s]
    j <- 0:9
    cf <- (-1)^j / (j + 1)                      # log(1 + x) / x
    pw <- outer(u, j, `^`)
    L0[s] <- pw %*% cf
    L1[s] <- pw[, 1:9, drop = FALSE] %*% (cf[-1] * (1:9))
    L2[s] <- pw[, 1:8, drop = FALSE] %*% (cf[-(1:2)] * (2:9) * (1:8))
  }
  list(L0 = L0, L1 = L1, L2 = L2)
}

# max_lambda D at given weights a: damped Newton on the concave dual.
.el_inner <- function(a, C, tot, lambda = NULL, maxit = 100L, n0 = NULL) {
  sc <- pmax(colSums(abs(C) * a), abs(tot))
  C <- C / rep(sc, each = nrow(C))
  tot <- tot / sc
  smp <- !is.null(n0)
  q <- if (smp) a else pmax(a - 1, 0)
  e <- if (smp) tot / (length(a) + n0) else 0 * tot
  t <- NULL                                     # C l at the last l of D()
  D <- function(l) {
    t <<- drop(C %*% l)
    u <- sum(l * e)
    x <- q * t - u
    if (any(!is.finite(x)) || any(x <= -1) || u >= 1) return(-Inf)
    if (smp) return(sum(log1p(x)) + n0 * log1p(-u))
    sum(a * t * .el_L(x)$L0) - sum(l * tot)
  }
  l <- if (is.null(lambda)) numeric(ncol(C)) else lambda * sc
  v <- D(l)
  if (!is.finite(v)) {
    l <- numeric(ncol(C))
    v <- 0
    t <- NULL
  }
  conv <- FALSE
  for (it in seq_len(maxit)) {
    u <- sum(l * e)
    if (is.null(t)) t <- drop(C %*% l)
    k <- 1 / (1 + q * t - u)
    g <- drop(crossprod(C, a * k)) - (if (smp) e * (sum(k) + n0 / (1 - u)) else tot)
    if (max(abs(g)) < 1e-12) {
      conv <- TRUE
      break
    }
    H <- if (smp) crossprod((C * a - rep(e, each = nrow(C))) * k) + n0 / (1 - u)^2 * tcrossprod(e) else
      crossprod(C * (a * q * k^2), C)
    st <- .solve_eq(H, g, tol = 1e-15)
    if (is.null(st)) break
    st <- drop(st)
    dec <- sum(st * g)
    if (!is.finite(dec) || dec <= 0) break
    if (dec < 1e-16) {                          # last step; with a large weight rounding
      conv <- TRUE                              # errors keep the gradient above 1e-12
      if (is.finite(D(l + st))) l <- l + st
      break
    }
    lam <- 1
    repeat {
      vn <- D(l + lam * st)
      if (is.finite(vn) && vn >= v + 1e-4 * lam * dec - 1e-13 * (abs(v) + 1)) break
      lam <- lam / 2
      if (lam < 1e-12) break
    }
    if (lam < 1e-12) {
      conv <- max(abs(g)) < 1e-8
      break
    }
    l <- l + lam * st
    v <- vn
    if (max(abs(l)) > 1e10) break               # totals outside the convex cone
  }
  k <- 1 / (1 + q * drop(C %*% l) - sum(l * e))
  list(lambda = l / sc, value = v, k = k, conv = conv)
}

# Value, gradient and Hessian of P(gamma).
.el_profile <- function(xi, d, lambda = NULL, deriv = TRUE) {
  a <- .a_obs(xi, d)
  if (any(!is.finite(a))) return(NULL)
  s <- .el_inner(a, d$Cmat, d$Ctot, lambda, n0 = d$el_n0)
  if (!s$conv) return(NULL)
  if (!deriv) return(s)
  eo <- .eta_obs(xi, d)
  r1 <- d$link$r1(eo)
  u <- cbind(d$V, d$y)
  t <- drop(d$Cmat %*% s$lambda)
  if (is.null(d$el_n0)) {
    q <- pmax(a - 1, 0)
    L <- .el_L(q * t)
    pos <- a > 1
    Da <- t * L$L0 + ifelse(pos, a * t^2 * L$L1, 0)
    Daa <- ifelse(pos, 2 * t^2 * L$L1 + a * t^3 * L$L2, 0)
    Dat <- d$Cmat * (s$k - ifelse(pos, a * t * s$k^2, 0))
    Hll <- crossprod(d$Cmat * (a * q * s$k^2), d$Cmat)
  } else {
    e <- d$Ctot / (length(a) + d$el_n0)
    ac <- d$Cmat * a - rep(e, each = length(a))
    Da <- t * s$k
    Daa <- -Da^2
    Dat <- d$Cmat * s$k - ac * (t * s$k^2)
    Hll <- crossprod(ac * s$k) + d$el_n0 / (1 - sum(s$lambda * e))^2 * tcrossprod(e)
  }
  s$grad <- -colSums(u * (Da * a * r1))
  Hgg <- crossprod(u * (Daa * (a * r1)^2 + Da * a * (r1^2 - d$link$d1(eo))), u)
  Hgl <- -crossprod(u * (a * r1), Dat)
  s$gn <- Hgl %*% .solve_safe(Hll, t(Hgl))      # Gauss-Newton part
  s$H <- Hgg + s$gn
  s$gscale <- colSums(abs(u) * (abs(Da) * a * r1)) + 1e-300
  s
}

# Newton iterations for gamma from the Chang-Kott solution (or, if these
# equations failed, from the current value).
.gamma_el <- function(xi, d, ctl) {
  ig <- .idx_gamma(d)
  g <- xi[ig]
  typ <- d$typ[ig]
  cur <- .el_profile(xi, d)
  if (is.null(cur)) return(list(xi = xi, conv = FALSE, iter = 0L))
  conv <- FALSE
  for (it in seq_len(ctl$maxit)) {
    H <- (cur$H + t(cur$H)) / 2
    ev <- eigen(H / tcrossprod(1 / typ), symmetric = TRUE, only.values = TRUE)$values
    if (min(ev) <= 1e-10 * max(abs(ev))) H <- cur$gn
    st <- .solve_eq(H, -cur$grad)
    if (is.null(st)) break
    st <- drop(st)
    dec <- -sum(st * cur$grad)
    if (!is.finite(dec) || dec < 0) break
    lam <- 1
    repeat {
      nw <- .el_profile(.with_gamma(xi, d, g + lam * st), d, cur$lambda)
      if (!is.null(nw) && nw$value <= cur$value - 1e-4 * lam * dec +
          1e-12 * (abs(cur$value) + 1)) break
      lam <- lam / 2
      if (lam < 1e-10) break
    }
    if (lam < 1e-10) {
      conv <- max(abs(st) / pmax(abs(g), typ)) < 1e-6
      break
    }
    g <- g + lam * st
    cur <- nw
    if (max(abs(lam * st) / pmax(abs(g), typ)) < 1e-9) {
      conv <- TRUE
      break
    }
  }
  list(xi = .with_gamma(xi, d, g), conv = conv, iter = it, value = cur$value)
}

# Calibration factors k_i at xi (1 for the other methods).
.el_k <- function(xi, d) {
  if (!isTRUE(d$el)) return(rep(1, length(d$y)))
  .el_inner(.a_obs(xi, d), d$Cmat, d$Ctot, n0 = d$el_n0)$k
}
