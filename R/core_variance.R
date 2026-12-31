# Variance estimation ------------------------------------------------------

# ---- Derivatives with respect to xi --------------------------------------

# Weighted sum over rows of (d m0_i / d xi) and of (d lodds_i / d xi):
# returns sum_i a_i d m0_i + b_i d lodds_i. Expectations under the base
# density are differentiated through its score, so g need not be smooth.
.grad_m0_lodds <- function(xi, d, X, V, mm, a, b = NULL) {
  k <- mm$k
  s <- .split(xi, d)
  if (is.null(d$fam)) {
    E <- k$Y - k$mu
    kb <- E / s$sigma^2
    kd <- list(E^2 / s$sigma^2 - 1)
  } else {
    kb <- d$fam$kb(k$Y, k$mu, k$eta, s$disp)
    kd <- d$fam$kd(k$Y, k$mu, k$eta, s$disp)
  }
  lam <- if (d$model == "sample") -d$link$r0(k$E) else
    -(d$link$r0(k$E) + d$link$r1(k$E))
  W0G <- k$W0 * (mm$G - mm$m0)
  cb <- a * rowSums(W0G * kb)
  cd <- if (d$D) .cb(lapply(kd, function(K) a * rowSums(W0G * K)))
  c1 <- a * rowSums(W0G * lam)
  cy <- a * rowSums(W0G * lam * k$Y)
  if (!is.null(b)) {
    r1 <- if (d$model == "sample") d$link$r1(k$E) else 0
    cb <- cb + b * (rowSums(k$W0 * kb) - rowSums(k$W1 * kb))
    if (d$D) cd <- cd + .cb(lapply(kd, function(K)
      b * (rowSums(k$W0 * K) - rowSums(k$W1 * K))))
    c1 <- c1 + b * (rowSums(k$W0 * lam) - rowSums(k$W1 * r1))
    cy <- cy + b * (rowSums(k$W0 * lam * k$Y) - rowSums(k$W1 * r1 * k$Y))
  }
  c(crossprod(X, cb), if (d$D) colSums(cd), crossprod(V, c1), sum(cy))
}

# ---- Variance of the calibration totals ----------------------------------

# Variance of sum_R w_i c_i / p_i minus the totals under the design.
.ck_vmat_design <- function(nr, des) {
  function(xi, d) {
    C <- .cal_cmat(xi, d)
    a <- .a_obs(xi, d)
    Co <- .cal_own(xi, d)
    C0 <- if (!is.null(Co)) .need_own0(.cal_own0(xi, d, nr), nr)
    V <- .des_var(C * a - if (is.null(Co)) 0 else Co * d$w,
                  if (!is.null(C0)) -C0 * nr$w, C * a, d$w / a, d, nr, des)
    Vt <- .tv(d, .cal_names(d))
    if (is.null(Vt)) V else V + Vt[-1L, -1L]
  }
}

.need_own0 <- function(C0, nr) {
  if (nr$n && is.null(C0)) {
    stop("With a survey design, totals taken from the sample need the ",
         "covariates of all sampled units.", call. = FALSE)
  }
  C0
}

# ---- Sandwich variance ---------------------------------------------------
#
# Every estimator solves sum_U psi_i = 0 with sample-level contributions
#   theta rows:       m_i R_i s_i  (m_i = 1, or w_i under informative sampling)
#   calibration rows: a_i c_i - w_i co_i,  a_i = w_i R_i / p_i, where co_i is the
#                     part of c_i whose totals come from the sample (constants
#                     dropped for known totals)
#   mean-score rows:  m_i q_i (respondents and nonrespondents)
#   Y(k) row:         w_i e_ki - u g_i, with
#     e_1 = R g / p, e_2 = R g + (1 - R) m0(z),
#     e_3 = R {g + o (m0(z) - m0bar)} + (1 - R) m0bar,
#     and g replaced by g - Ybar if N is the sum of the weights.
# u = 1 for the finite population and u = 0 if the sampling fraction is ignored.
# E(w_i e_ki I_i(S) - g_i | z_i) = 0 under the fitted models, which gives the
# blocks of B below (Poisson approximation to the first phase; w = 1 with u = 1
# leaves the response phase only). fixed = TRUE conditions on the sample size:
# with psi_b,i = I_i(S) - pi_i, B is replaced by B - B_.b B_b. / B_bb, the usual
# approximation for fixed-size designs with large entropy. B_.b is zero for the
# theta and mean-score rows unless sampling is informative, and for totals of
# the sample. With a design, the variance is instead that of the linearised
# contributions (.des_var). Totals from other sources add S V_T S', S the
# derivative of the estimator with respect to the totals.

# Inverse Jacobian, contributions of the xi rows and their variance B.
.sand_parts <- function(xi, d, nr, des = NULL, fixed = TRUE,
                        Ai = .solve_eq(.A_stack(xi, d, M1), diag(length(xi)))) {
  M1 <- if (d$method == "chang_kott") .ck_M(xi, d) else NULL
  if (is.null(Ai)) return(NULL)
  a <- .a_obs(xi, d)
  w <- d$w
  u <- .u(d)
  p <- length(xi)
  it <- .idx_theta(d)
  ig <- .idx_gamma(d)
  ht <- d$method %in% c("calibration", "chang_kott")
  qR <- matrix(0, length(w), p)
  qR[, it] <- .scores_theta(xi, d)
  qRc <- matrix(0, nr$n, p)
  qD <- qR
  C <- Ck <- Co <- C0 <- dT <- Vt <- NULL
  if (ht) {
    tr <- function(M) if (is.null(M) || is.null(M1)) M else M %*% t(M1)
    C <- tr(.cal_cmat(xi, d))
    Co <- tr(.cal_own(xi, d))
    Ck <- if (is.null(Co)) C else C - Co
    qR[, ig] <- qD[, ig] <- C * a
    if (!is.null(Co)) {
      qR[, ig] <- qR[, ig] - Co * w
      C0 <- .cal_own0(xi, d, nr)
      if (!is.null(des)) C0 <- .need_own0(C0, nr)
      C0 <- tr(C0)
      if (!is.null(C0)) qRc[, ig] <- -C0 * nr$w
    }
    Vt <- .tv(d, .cal_names(d))
    if (!is.null(Vt)) {
      G <- if (!is.null(M1)) M1 else {
        b <- .split(xi, d)$beta[d$xt_idx]
        rbind(cbind(diag(d$Q), matrix(0, d$Q, length(b))), c(rep(0, d$Q), b))
      }
      dT <- cbind(0, Ai[, ig, drop = FALSE] %*% G)
    }
  } else if (d$method == "mle") {
    qR[, ig] <- qD[, ig] <- .scores_gamma(xi, d)
  } else {
    q <- .q_mip(xi, d)
    qR[, ig] <- q$R
    qRc[, ig] <- q$Rc
    if (!is.null(des$miss)) {                    # scores if they had not responded
      d1 <- d
      d1$X0 <- d$X
      d1$V0 <- d$V
      d1$m0 <- d$m
      qD[, ig] <- q$R - .q_mip(xi, d1)$Rc
    }
    Vt <- .tv(d, character(0))
    if (!is.null(Vt)) dT <- matrix(0, p, 1L)
  }
  if (is.null(des)) {
    S <- qR
    if (ht) S[, ig] <- 0
    B <- crossprod(S) + (if (ht) 0 else crossprod(qRc))
    if (ht) {
      B[ig, ig] <- .two_phase(C, Co, a, w, u)
      B[it, ig] <- crossprod(S[, it, drop = FALSE], qR[, ig] - u * Ck)
      B[ig, it] <- t(B[it, ig])
    }
  } else {
    B <- .des_var(qR, qRc, qD, w / a, d, nr, des)
  }
  w_nr <- nr$n && nr$w_obs
  bR <- .bfac(w, d)
  bRc <- if (w_nr) .bfac(nr$w, d) else numeric(nr$n)
  Bbb <- if (!nr$w_obs) sum(bR * a / w) else sum(bR) + sum(bRc)
  fixed <- fixed && is.null(des) && Bbb > 1e-8 * length(w)
  inf <- !is.null(d$m)
  bx <- numeric(p)
  if (fixed) {
    if (ht) bx[ig] <- colSums(Ck * (a * bR))
    if (inf) {
      bx[it] <- colSums(qR[, it, drop = FALSE] * bR)
      if (!ht) bx[ig] <- colSums(qR[, ig, drop = FALSE] * bR) +
        colSums(qRc[, ig, drop = FALSE] * bRc)
    }
    B <- B - tcrossprod(bx) / Bbb
  }
  list(Ai = Ai, qR = qR, qRc = qRc, qD = qD, B = B, C = C, Ck = Ck, Co = Co,
       C0 = C0, a = a, u = u, ht = ht, it = it, ig = ig, bR = bR, bRc = bRc,
       Bbb = Bbb, bx = bx, fixed = fixed, inf = inf, w_nr = w_nr, dT = dT, Vt = Vt,
       own_N = .is_own(d, "(Intercept)"))
}

# Variance of N times an estimator. r: contributions AR (respondents), ARc
# (nonrespondents) and Dl = AR minus the contribution without response; expected
# contributions GR given (y, z) and G0 (their mean under f_0) over response and
# sampling; Fu(c), the finite-population part of the own block for GR - c;
# derivative D; the estimate itself; div, TRUE for estimators divided by the sum of
# the weights instead of a known N; dT and dN, direct derivatives w.r.t. the
# totals (EL and response-at-random weights).
.row_var <- function(P, r, d, nr, des) {
  L <- drop(r$D %*% P$Ai)                                # D A^{-1}
  div <- P$own_N || isTRUE(r$div)
  c0 <- if (div) r$est else 0
  AR <- r$AR - d$w * c0
  ARc <- if (nr$n) r$ARc - (if (P$w_nr) nr$w else 0) * c0 else r$ARc
  ext <- 0
  if (!is.null(P$Vt)) {
    s <- drop(r$D %*% P$dT)
    s[1L] <- s[1L] - (if (div) 0 else r$est) + (if (is.null(r$dN)) 0 else r$dN)
    if (!is.null(r$dT)) s[-1L] <- s[-1L] + r$dT
    ext <- drop(s %*% P$Vt %*% s)
  }
  if (!is.null(des)) {
    v <- .des_var(AR - drop(P$qR %*% L), if (nr$n) ARc - drop(P$qRc %*% L),
                  r$Dl - drop(P$qD %*% L), d$w / P$a, d, nr, des)
    return(v[1L, 1L] + ext)
  }
  GR <- r$GR - c0
  Bxk <- drop(crossprod(P$qR, AR - P$u * GR))
  if (P$ht) {
    ig <- P$ig
    Bxk[ig] <- crossprod(P$qR[, ig], AR) - P$u * crossprod(P$Ck * P$a, GR)
    if (!is.null(P$Co) && nr$n) {
      Bxk[ig] <- Bxk[ig] + (if (!is.null(P$C0)) crossprod(P$qRc[, ig, drop = FALSE], ARc) else
        -crossprod(P$Co * (P$a - d$w), AR - r$Dl))
    }
  } else if (d$method == "mip" && nr$n) {
    Bxk <- Bxk + drop(crossprod(P$qRc, ARc - P$u * (r$G0 - c0)))
  }
  Bkk <- sum(AR^2) + sum(ARc^2) - P$u * r$Fu(c0)
  if (P$fixed) {
    bk <- sum(P$bR * AR) + (if (P$w_nr) sum(P$bRc * ARc) else 0)
    Bkk <- Bkk - bk^2 / P$Bbb
    Bxk <- Bxk - P$bx * bk / P$Bbb
  }
  Bkk - 2 * sum(L * Bxk) + drop(L %*% P$B %*% L) + ext
}

# Variance of sum_R Q_i(xi_hat) for rows with mean zero given z among
# respondents (functions of the theta-scores or of y - E_R(y | z)); D is the
# derivative of the sum with respect to xi.
.theta_row_var <- function(Q, D, P, d, nr, des) {
  L <- D %*% P$Ai
  ext <- 0
  if (!is.null(P$Vt)) {
    s <- D %*% P$dT
    ext <- unname(s %*% P$Vt %*% t(s))
  }
  if (!is.null(des)) {
    return(.des_var(Q - P$qR %*% t(L), -P$qRc %*% t(L), Q - P$qD %*% t(L),
                    d$w / P$a, d, nr, des) + ext)
  }
  Bxq <- crossprod(P$qR, Q)
  if (P$ht) Bxq[P$ig, ] <- crossprod(P$qR[, P$ig] - P$u * P$Ck, Q)
  Bqq <- crossprod(Q)
  if (P$fixed) {
    bq <- if (P$inf) colSums(Q * P$bR) else numeric(ncol(Q))
    Bqq <- Bqq - tcrossprod(bq) / P$Bbb
    Bxq <- Bxq - tcrossprod(P$bx, bq) / P$Bbb
  }
  LB <- L %*% Bxq
  unname(Bqq - LB - t(LB) + L %*% P$B %*% t(L)) + ext
}

# Row of the Horvitz-Thompson type estimator. With empirical likelihood the
# weights are a_i k_i, which to first order replaces g by its residual from the
# regression on c with weights a (a - 1), plus the regression on the totals. With
# d$el_n0 the regression has the covariances in core_el.R.
.row_Y1 <- function(xi, d, nr, a = .a_obs(xi, d), mz = NULL) {
  g <- g0 <- d$g(d$y)
  dT <- NULL
  add <- 0
  add0 <- rep(0, nr$n)
  if (isTRUE(d$el)) {
    s <- d$el_n0
    cg <- if (is.null(s)) crossprod(d$Cmat * pmax(a * (a - 1), 0), g) else
      crossprod(d$Cmat * a, a * g) - colSums(d$Cmat * a) * sum(a * g) / (length(a) + s)
    b <- .solve_safe(.ck_vmat(xi, d), cg)
    g <- g - drop(d$Cmat %*% b)
    dT <- b
    Co <- .cal_own(xi, d)
    if (!is.null(Co)) {
      add <- drop(Co %*% b)
      C0 <- .cal_own0(xi, d, nr)
      if (nr$n) add0 <- if (is.null(C0)) NA else nr$w * drop(C0 %*% b)
    }
  }
  D <- numeric(length(xi))
  D[.idx_gamma(d)] <- -crossprod(cbind(d$V, d$y),
                                 a * g * d$link$r1(.eta_obs(xi, d)))
  G <- g + add
  list(AR = g * a + d$w * add, ARc = add0, GR = G, G0 = mz, D = D, Dl = g * a,
       Fu = function(c) sum(a * (G - c)^2), imp = 0, est = sum(a * g0) / d$N,
       dT = dT)
}

# Row of Y(2), respondents' values and E_0 of nonrespondents. m: moments of nonrespondents
# from .mom_Rc(), m1: E_0 of respondents.
.row_Y2 <- function(xi, d, nr, m, m1) {
  w <- d$w
  g <- d$g(d$y)
  m0 <- m$m0
  list(AR = w * g, ARc = nr$w * m0, GR = g, G0 = m0, Dl = w * (g - m1),
       D = .grad_m0_lodds(xi, d, nr$X, nr$V, m, nr$w),
       Fu = function(c) sum(w * (g - c)^2) + sum(nr$w * ((m0 - c)^2 - m$v0)),
       imp = sum(nr$w^2 * m$v0), est = (sum(w * g) + sum(nr$w * m0)) / .N_hat(d, nr),
       div = TRUE)
}

# Rows of Y(1), Y(2) and Y(3) for .row_var(). P: see .sandwich().
.mean_rows <- function(xi, d, nr, P) {
  w <- d$w
  g <- d$g(d$y)
  k <- .kernel(xi, d)
  rows <- list()
  Nh <- .N_hat(d, nr)
  if (nr$n && nr$cov_obs) m <- .mom_Rc(xi, d, nr$X, nr$V)
  mz <- if (nr$n && nr$cov_obs) m$m0 else rep(0, nr$n)      # used by "mip" only
  mr <- .mom_Rc(xi, d, k = k)
  if (nr$w_obs && nr$cov_obs) {
    rows$Y2 <- .row_Y2(xi, d, nr, m, mr$m0)
  }
  pz <- .p_z0(xi, d, k)
  if (!anyNA(pz)) {
    mb <- sum(pz * mr$m0)
    vb <- sum(pz * (mr$v0 + (mr$m0 - mb)^2))
    W0 <- .w_miss(d, nr)
    dl <- W0 * pz * (mr$m0 - mb) / w
    rows$Y3 <- list(
      AR = w * (g + dl), ARc = nr$w * mb, GR = g, G0 = mz, Dl = w * (g + dl - mb),
      D = .grad_m0_lodds(xi, d, d$X, d$V, mr, W0 * pz, W0 * pz * (mr$m0 - mb)),
      Fu = function(c) sum(w * ((g - c)^2 + 2 * (g - c) * dl)) +
        W0 * ((mb - c)^2 - vb),
      imp = if (nr$w_obs) sum(nr$w^2) * vb else W0^2 / max(nr$n, 1L) * vb,
      est = (sum(w * g) + W0 * mb) / Nh, div = nr$w_obs)
    if (!nr$w_obs) {
      # W0 = N - sum_R w: N Y(3) = N m0bar + sum_R w (g - m0bar), so that
      # nonrespondents contribute nothing and g is replaced by g - m0bar
      rows$Y3$AR <- rows$Y3$Dl
      rows$Y3$ARc <- numeric(nr$n)
      rows$Y3$GR <- g - mb
      rows$Y3$Fu <- function(c) sum(w * ((g - mb - c)^2 + 2 * (g - mb - c) * dl)) +
        W0 * (c^2 - vb)
      rows$Y3$dN <- mb
      if (nr$n == 0L) rows$Y3$imp <- 0
    }
  }
  if (P$ht && P$own_N) {
    # The weights a k add up to N, the sum of the weights, so Y(1) is a weighted mean:
    # linearise it around itself. The nonrespondents' part of N cannot be used, as
    # the blocks of the calibration rows estimate theirs from the respondents.
    e1 <- sum(P$a * .el_k(xi, d) * g) / d$N
    d1 <- d
    d1$g <- function(y) d$g(y) - e1
    rows$Y1 <- .row_Y1(xi, d1, nr, P$a, mz - e1)
    rows$Y1$est <- 0
  } else {
    rows$Y1 <- .row_Y1(xi, d, nr, P$a, mz)
  }
  list(rows = rows, mz = mz)
}

# P: the result of .sand_parts() or, for other estimating equations, a list with
# the same elements.
.sandwich <- function(xi, d, nr, des = NULL, imputation = "mean", M = 5L,
                      fixed = TRUE, P = .sand_parts(xi, d, nr, des, fixed)) {
  if (is.null(P)) return(NULL)
  o <- .mean_rows(xi, d, nr, P)
  rows <- o$rows
  Nh <- .N_hat(d, nr)
  v <- c(Y1 = NA_real_, Y2 = NA_real_, Y3 = NA_real_)
  for (nm in names(rows)) {
    vk <- .row_var(P, rows[[nm]], d, nr, des)
    if (imputation == "draw") vk <- vk + rows[[nm]]$imp / M
    v[nm] <- vk / (if (nm == "Y1") d$N else Nh)^2
  }
  V <- P$Ai %*% P$B %*% t(P$Ai)
  if (!is.null(P$Vt)) V <- V + P$dT %*% P$Vt %*% t(P$dT)
  list(vcov = V, var = v, parts = P, mz = o$mz)
}

# ---- Is sampling informative given the covariates? -----------------------
#
# If w is unrelated to y given z, the weighted scores sum_R (w_i - wbar) s_i
# have mean zero at the unweighted estimates. The Wald statistic of this sum is
# the score form of the comparison of weighted and unweighted estimates
# (Pfeffermann, 1993).
.informative_test <- function(xi, d, nr, P, des) {
  if (!is.null(d$m) || !isTRUE(stats::sd(d$w) > 1e-8 * mean(d$w))) return(NULL)
  S <- .scores_theta(xi, d)
  dw <- d
  dw$m <- d$w - mean(d$w)
  D <- if (d$model == "sample") .jac_theta(xi, dw) else .jac_glm(xi, dw)
  Q <- S * dw$m
  .wald_sum(colSums(Q), .theta_row_var(Q, D, P, d, nr, des), des)
}

# Wald test of a zero mean for a sum u with estimated variance V, allowing for
# a singular V. With a design, V has k = .des_df(des) degrees of freedom.
.wald_sum <- function(u, V, des = NULL) {
  s <- sqrt(pmax(diag(V), 0))
  ok <- s > 1e-10 * max(s, 0)
  if (!any(ok)) return(NULL)
  u <- u[ok] / s[ok]
  e <- eigen(V[ok, ok, drop = FALSE] / tcrossprod(s[ok]), symmetric = TRUE)
  j <- e$values > 1e-8 * max(e$values)
  W <- sum(drop(crossprod(e$vectors[, j, drop = FALSE], u))^2 / e$values[j])
  q <- sum(j)
  k <- .des_df(des)
  if (sum(ok) > k) return(NULL)                 # V cannot have full rank
  c(statistic = W, df = q, p.value = .ar_pval(W, q, k))
}

# ---- Conditional variance (28)-(29) --------------------------------------

# Randomisation version: s11 - s12' S22^{-1} s12 under the Poisson two-phase
# approximation, for the weighted mean of `m`.
.var_lin <- function(xi, d, m = d$g(d$y)) {
  a <- .a_obs(xi, d)
  f <- pmax(a * (a - 1), 0)
  s11 <- sum(f * m^2) / d$N^2
  if (d$method == "mle") return(s11)
  C <- .cal_cmat(xi, d)
  s12 <- colSums(C * (f * m)) / d$N
  s11 - sum(s12 * .solve_safe(crossprod(C * f, C), s12))
}

# Model-based version (Section 7.4 of the paper): moments over y ~ f_S and
# R ~ Bernoulli(p) for the units of the fixed sample. Sample route only.
.var_lin_model <- function(xi, d, nr) {
  full <- nr$n > 0L && nr$cov_obs && nr$w_obs &&
    (d$method != "chang_kott" || !is.null(nr$C))
  X <- if (full) rbind(d$X, nr$X) else d$X
  V <- if (full) rbind(d$V, nr$V) else d$V
  w <- if (full) c(d$w, nr$w) else d$w
  s <- .split(xi, d)
  k <- .kernel(xi, d, X, V)
  a <- if (full || nr$n == 0L) 1 else 1 / k$pi
  om <- rep(d$gh$w, each = nrow(X))
  ip <- d$link$ip(k$E)
  G <- .gmat(d, k$Y)
  eg <- rowSums(om * G)
  f <- a * w^2
  s11 <- sum(f * (rowSums(om * G^2 * ip) - eg^2)) / d$N^2
  if (d$method == "mle") return(s11)
  C <- if (d$method == "chang_kott") {
    if (full) rbind(d$Cmat, nr$C) else d$Cmat
  } else .cal_cmat(xi, d, X, V)
  s12 <- colSums(C * (f * (rowSums(om * G * ip) - eg))) / d$N
  S22 <- crossprod(C * (f * (rowSums(om * ip) - 1)), C)
  s11 - sum(s12 * .solve_safe(S22, s12))
}
