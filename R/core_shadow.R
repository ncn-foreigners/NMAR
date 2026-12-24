# Confidence set for the mean under a linear shadow model ------------------
#
# If E(e | v, g) = B'(v, g) in the population, with e the covariates excluded from
# the response model, and response does not depend on e given (v, y), then B is
# estimated from the respondents whatever the response mechanism, and
#   h(t) = T_e - B_v'T_v - b N t
# has mean zero at t = the mean of g. h and its variance matrix
# W(t) = W0 + t W1 + t^2 W2 give the Anderson-Rubin statistic
# AR(t) = h'W^{-1}h -> chi^2_L. For L = 1 the set solves a quadratic inequality
# (Fieller). AR(t) tends to b'W2^{-1}b, the Wald statistic of b = 0, for
# t -> +-Inf, so the set is unbounded if and only if b = 0 is not rejected.

.shadow_set <- function(object, level) {
  d <- object$d
  nr <- object$nr
  des <- object$design
  z <- .ar_vars(object)
  w <- d$w
  g <- d$g(d$y)
  Q <- d$Q
  L <- length(z$je)
  N <- d$N
  E <- z$C[, z$je, drop = FALSE]
  X <- cbind(d$V, g)
  Mi <- .solve_eq(crossprod(X * w, X), diag(Q + 1L))
  if (is.null(Mi)) stop("The outcome is collinear with the response-model covariates.")
  B <- Mi %*% crossprod(X * w, E)
  r <- E - X %*% B
  Vtot <- drop(crossprod(z$cf, z$tot))
  h0 <- z$tot[z$je] - drop(crossprod(B[seq_len(Q), , drop = FALSE], Vtot))
  b <- B[Q + 1L, ]
  H <- cbind(unname(h0), unname(-N * b))                    # h(t) = H (1, t)'

  # contributions psi_i(t) = P0_i + t P1_i: -w k r with k = x'M^{-1}(T_v, N t)
  Tt <- cbind(c(Vtot, 0), c(rep(0, Q), N))
  k <- X %*% Mi %*% Tt
  P <- cbind(-w * k[, 1L] * r, -w * k[, 2L] * r)
  G <- -z$cf %*% B[seq_len(Q), , drop = FALSE]
  G[cbind(z$je, seq_len(L))] <- G[cbind(z$je, seq_len(L))] + 1
  any_own <- any(z$own) || z$own_N
  P0 <- NULL
  if (any_own) {
    if (nr$n && is.null(z$C0)) {
      stop("With totals of the sample, the linear shadow model needs the ",
           "covariates of all sampled units.")
    }
    ownc <- function(C, w) {
      cbind(w * (t(t(C) * z$own) %*% G),
            if (z$own_N) -w %o% b else matrix(0, length(w), L))
    }
    P <- P + ownc(z$C, w)
    if (nr$n) P0 <- ownc(z$C0, nr$w)
  }
  # sum of v_i a_i r_i r_i', a = w k(t), as blocks of (1, t)
  lin <- function(v) {
    m0 <- crossprod(r * (v * w * k[, 1L]), r)
    m1 <- crossprod(r * (v * w * k[, 2L]), r) / 2
    rbind(cbind(m0, m1), cbind(m1, 0 * m0))
  }
  # Variance of known totals: sum a (a - u) r r'. With totals of the sample the
  # finite-population part, b b' sum (g - t)^2, is not subtracted (conservative).
  if (is.null(des)) {
    W <- crossprod(P) + (if (is.null(P0)) 0 else crossprod(P0))
    if (!any_own && .u(d) == 1) W <- W - lin(1)
    if (object$sampling != "poisson") {
      bx <- colSums(P * .bfac(w, d))
      if (!is.null(P0)) bx <- bx + colSums(P0 * .bfac(nr$w, d))
      Bbb <- if (nr$n && nr$w_obs) sum(.bfac(w, d)) + sum(.bfac(nr$w, d)) else
        sum(.bfac(w, d)) * N / sum(w)
      if (Bbb > 1e-8 * length(w)) W <- W - tcrossprod(bx) / Bbb
    }
  } else {
    q <- .full_rows(P, P0, d, nr)
    W <- des$var(q)
    if (!is.null(des$miss)) {
      W <- W + crossprod(q * des$miss, q)
      if (!any_own) W <- W - lin(des$miss[d$rows] * w)
    }
  }
  if (!is.null(z$Vt)) {
    S <- rbind(c(rep(0, L), if (z$own_N) rep(0, L) else -b),
               cbind(G, matrix(0, nrow(G), L)))
    W <- W + t(S) %*% z$Vt %*% S
  }
  W <- unname((W + t(W)) / 2)
  i0 <- seq_len(L)
  i1 <- L + i0
  Wt <- function(t) W[i0, i0, drop = FALSE] + t * (W[i0, i1, drop = FALSE] +
    W[i1, i0, drop = FALSE]) + t^2 * W[i1, i1, drop = FALSE]
  cv <- (W[i0, i1, drop = FALSE] + W[i1, i0, drop = FALSE])
  sd0 <- sqrt(pmax(diag(W)[i0] + mean(g)^2 * diag(W)[i1], 1e-300))
  AR <- function(co, si) {                       # at (co + si t) in projective form
    if (L == 1L) return((H[1L] * co + H[2L] * si)^2 /
                          (co^2 * W[1L] + co * si * cv[1L] + si^2 * W[4L]))
    vapply(seq_along(co), function(q) {
      V <- (co[q]^2 * W[i0, i0] + co[q] * si[q] * cv + si[q]^2 * W[i1, i1]) /
        tcrossprod(sd0)
      h <- drop(H %*% c(co[q], si[q])) / sd0
      x <- tryCatch(solve(V, h, tol = 0), error = function(e) NULL)
      if (is.null(x)) NA_real_ else sum(h * x)
    }, 0)
  }
  cr <- .ar_crit(level, L, .des_df(des))
  est <- if (L == 1L) h0 / (N * b) else NA_real_
  m <- sum(w * g) / sum(w)
  s <- max(stats::sd(g), 1e-300)
  # t = m + s tan(f): the whole line, including f = +-pi/2
  at <- function(f) AR(cos(f), m * cos(f) + s * sin(f))
  f <- seq(-pi / 2, pi / 2, length.out = 2001L)
  a <- at(f)
  j <- which.min(a)
  o <- stats::optimize(at, f[c(max(j - 1L, 1L), min(j + 1L, length(f)))], tol = 1e-10)
  tt <- function(f) if (abs(abs(f) - pi / 2) < 1e-12) sign(f) * Inf else m + s * tan(f)
  if (L > 1L) est <- tt(o$minimum)
  if (o$objective < a[j] || L == 1L) {
    f0 <- if (L == 1L) atan((est - m) / s) else o$minimum
    f <- c(f, f0)
    a <- c(a, at(f0))
    a <- a[order(f)]
    f <- sort(f)
  }
  ok <- !is.na(a) & a <= cr
  set <- NULL
  if (any(ok)) {
    rl <- rle(ok)
    last <- cumsum(rl$lengths)
    first <- last - rl$lengths + 1L
    cut <- function(i) tt(stats::uniroot(function(x) at(x) - cr, f[i + 0:1],
                                         tol = 1e-13)$root)
    set <- t(vapply(which(rl$values), function(q)
      c(if (first[q] == 1L) -Inf else cut(first[q] - 1L),
        if (last[q] == length(f)) Inf else cut(last[q])), numeric(2L)))
  }
  wi <- which(abs(f) < pi / 2 - 1e-3)
  se <- if (L == 1L) sqrt(max(Wt(est)[1L], 0)) / abs(N * b) else NA_real_
  ug <- unique(g)
  lim <- if (length(ug) == 2L) range(ug) else c(-Inf, Inf)
  if (!is.null(set) && all(is.finite(lim))) {
    set <- cbind(pmax(set[, 1L], lim[1L]), pmin(set[, 2L], lim[2L]))
    set <- set[set[, 1L] <= set[, 2L], , drop = FALSE]
    if (!nrow(set)) set <- NULL
  }
  if (!is.null(set)) colnames(set) <- c("lower", "upper")
  list(mean = set, estimate = unname(est), se = se, L = L, crit = cr,
       instruments = colnames(E), min_AR = min(a, na.rm = TRUE),
       relevance = c(statistic = a[length(a)], df = L,
                     p.value = .ar_pval(a[length(a)], L, .des_df(des))),
       curve = data.frame(mean = m + s * tan(f[wi]), AR = a[wi]),
       reset = .shadow_reset(object, X, r, w, g))
}

# Is E(e | v, g) linear? Score test, among respondents, of adding g^2 and the
# products of g with the other response-model covariates.
.shadow_reset <- function(object, X, r, w, g) {
  d <- object$d
  gs <- (g - mean(g)) / stats::sd(g)
  A <- cbind("g^2" = gs^2, if (d$Q > 1L) d$V * gs)
  A <- A[, setdiff(colnames(A), "(Intercept)"), drop = FALSE]
  Z <- cbind(X, A)
  colnames(Z) <- c(paste0("x", seq_len(ncol(X))), colnames(A))
  A <- A[, setdiff(colnames(A), .aliased(Z)), drop = FALSE]
  if (!ncol(A)) return(NULL)
  A <- A - X %*% .solve_safe(crossprod(X * w, X), crossprod(X * w, A))
  q <- do.call(cbind, lapply(seq_len(ncol(r)), function(j) A * (w * r[, j])))
  V <- if (is.null(object$design)) crossprod(q) else
    .des_var(q, NULL, q, 0, d, object$nr, object$design)
  .wald_sum(colSums(q), V, object$design)
}
