# Exponential tilting for categorical outcomes ------------------------------
#
# Assumptions:
#   response    P(R = 1 | y, v) = F(u(y, v)'gamma) with the outcome as a factor,
#               possibly with interactions; the other covariates of `outcome` are
#               instruments;
#   respondents P(y = k | x, R = 1) = f_1k(x). "cells": the shares of respondents in
#               every combination of covariate values, without a model (Riddles, Kim
#               and Im, 2016, section for categorical variables); "logit": a
#               multinomial logit model;
#   data        the covariates of all nonrespondents are observed.
# gamma solves the mean-score equations
#   sum_R w s_1(y, v) + sum_{R^c} w E_0{s_0(Y, v) | x} = 0,
# s_1 and s_0 the scores of log p and log(1 - p), f_0k prop. to f_1k O_k with
# O = (1 - p) / p. Nonrespondents then count with their expected categories f_0. The
# weights enter all equations. Standard errors include the estimation of f_1.
#
# The equations depend on the data only through sums over groups g of units with the
# same covariates: A1[g, k] respondents and A0[g] nonrespondents. This is why a
# solution takes little time for tables, whatever the counts are.
#
# Boundary. The solution can have O_k = 0 for a category (in some groups, with
# interactions): everybody in it responds. The coefficient is then infinite. With a
# saturated model this is the maximum of a concave likelihood subject to O >= 0, and
# EM algorithms approach it slowly. O_k = 0 also makes the equation of O_k vanish where
# it is not a solution; the sign of the score tells the two apart.

.method_categorical <- function() {
  list(label = "tilting for a categorical outcome", needs = "outcome",
       fit = .fit_categorical, mean = .mean_categorical)
}

.fit_categorical <- function(x, control, outcome_model = c("cells", "logit")) {
  outcome_model <- match.arg(outcome_model)
  d <- .cat_design(x, outcome_model)
  out <- list(coefficients = stats::setNames(numeric(d$q), x$u_names),
              converged = FALSE, levels = d$levels, instruments = d$instruments,
              options = list(outcome_model = outcome_model), d = d)
  d$f1 <- if (outcome_model == "cells") d$A1 / pmax(rowSums(d$A1), 1e-300) else
    .cat_logit(d, control)
  if (is.null(d$f1)) {
    warning("No convergence of the multinomial logit model: probably a category does ",
            "not occur for some covariate values (separation).", call. = FALSE)
    return(out)
  }
  g <- rowSums(d$A1) + d$A0 > 0
  B <- Reduce(`+`, lapply(seq_len(d$K), function(k) d$f1[, k] * d$U[[k]]))[g, , drop = FALSE]
  if (length(.aliased(B))) {
    stop("not identified: among respondents the instruments do not separate the ",
         "effects of all categories.", call. = FALSE)
  }
  s <- .cat_solutions(d, B, g, control)
  if (!length(s)) return(out)
  .cat_result(out, s, d, x)
}

.cat_design <- function(x, outcome_model) {
  R <- x$R
  if (!is.null(x$C)) stop("`calib` is not used by method = \"categorical\".",
                          call. = FALSE)
  if (all(R)) stop("There are no nonrespondents in the data.", call. = FALSE)
  if (anyNA(x$w)) stop("The weights of all nonrespondents are needed.", call. = FALSE)
  y <- droplevels(as.factor(x$y))
  K <- nlevels(y)
  if (K < 2L) stop("The outcome is constant among respondents.", call. = FALSE)
  Z <- cbind(x$V, x$X)
  if (anyNA(Z)) {
    stop("The covariates of all nonrespondents are needed; missing values in ",
         paste(unique(colnames(Z)[colSums(is.na(Z)) > 0]), collapse = ", "), ".",
         call. = FALSE)
  }
  id <- .row_groups(Z)
  one <- which(!duplicated(id))
  gr <- factor(id, levels = id[one])
  U <- .cat_u(x, y, one)
  gi <- as.integer(gr)
  A1 <- matrix(0, length(one), K)
  s <- rowsum(x$w[R], gi[R] + (as.integer(y) - 1L) * length(one))
  A1[as.integer(rownames(s))] <- s
  A0 <- numeric(length(one))
  s <- rowsum(x$w[!R], gi[!R])
  A0[as.integer(rownames(s))] <- s
  if (outcome_model == "cells" && any(A0 > 0 & rowSums(A1) == 0)) {
    stop("Cells with nonrespondents but without respondents: merge categories of ",
         "the covariates or use outcome_model = \"logit\".", call. = FALSE)
  }
  if (sum(rowSums(A1) + A0 > 0) < ncol(x$U)) {
    stop("not identified: ", ncol(x$U), " response parameters, ", length(one),
         " combinations of covariate values.", call. = FALSE)
  }
  d <- list(U = U, X = x$X[one, , drop = FALSE], A1 = A1, A0 = A0, K = K,
            q = ncol(x$U), levels = levels(y), y = as.integer(y), g1 = gi[R],
            g0 = gi[!R], w = x$w[R], w0 = x$w[!R], rows = which(R),
            rows0 = which(!R), N = sum(x$w), link = x$link,
            instruments = setdiff(colnames(x$X), .aliased(Z[R, , drop = FALSE])))
  if (x$variance == "superpopulation") d$u <- 0
  if (!length(d$instruments)) {
    stop("The outcome model has no covariate outside the response model: the ",
         "effect of the outcome on response is not identified.", call. = FALSE)
  }
  d
}

# Rows of the response model matrix for every category of the outcome.
.cat_u <- function(x, y, rows) {
  mf <- stats::model.frame(x$u_terms, x$data, na.action = stats::na.pass,
                           drop.unused.levels = TRUE)[rows, , drop = FALSE]
  lapply(levels(y), function(l) {
    mf[[x$y_name]] <- y[rep(which(y == l)[1L], length(rows))]
    U <- stats::model.matrix(x$u_terms, mf)
    if (!identical(colnames(U), x$u_names)) {
      stop("Categories of covariates without respondents must be merged.",
           call. = FALSE)
    }
    unname(U)
  })
}

# Number of the group of each row; equal rows have equal numbers.
.row_groups <- function(Z) {
  id <- rep(1, nrow(Z))
  for (j in seq_len(ncol(Z))) {
    k <- match(Z[, j], unique(Z[, j]))
    id <- id + (k - 1) * max(id)
    id <- match(id, unique(id))
  }
  id
}

# ---- Multinomial logit model of the respondents ---------------------------

.cat_logit <- function(d, control) {
  X <- d$X
  n <- rowSums(d$A1)
  k <- seq_len(d$K)[-1L]
  prob <- function(b) {
    e <- cbind(0, X %*% matrix(b, ncol(X)))
    e <- exp(e - .rmax(e))
    e / rowSums(e)
  }
  score <- function(b) c(crossprod(X, d$A1[, k] - n * prob(b)[, k]))
  sc <- rep(colSums(abs(X) * n) + 1e-300, length(k))
  s <- .newton(score, function(b) -.cat_info(X, prob(b), n), numeric(ncol(X) * length(k)),
               scale = sc, tol = control$tol, maxit = control$maxit)
  p <- prob(s$par)
  if (!s$conv) return(NULL)
  st <- .solve_eq(.cat_info(X, p, n), s$f)       # large steps: separation
  if (is.null(st) || max(abs(X %*% matrix(st, ncol(X)))) > 1e-3) return(NULL)
  p
}

# Information matrix, parameters ordered by category.
.cat_info <- function(X, p, n) {
  k <- seq_len(ncol(p))[-1L]
  do.call(rbind, lapply(k, function(a) do.call(cbind, lapply(k, function(b)
    crossprod(X, X * (n * p[, a] * ((a == b) - p[, b])))))))
}

# ---- Equations for gamma --------------------------------------------------

# Quantities for all groups and categories. `zero`: O_k = 0 there.
.cat_eval <- function(g, d, zero = NULL) {
  eta <- vapply(d$U, function(u) drop(u %*% g), numeric(nrow(d$X)))
  if (!is.null(zero)) eta[zero] <- 0             # not used
  l <- log(d$f1) + d$link$lo(eta)
  if (!is.null(zero)) l[zero] <- -Inf
  mx <- .rmax(l)
  f0 <- exp(l - mx)
  s <- rowSums(f0)
  r1 <- d$link$r1(eta)
  if (!is.null(zero)) r1[zero] <- 0
  list(eta = eta, f0 = f0 / s, logO = mx + log(s), r1 = r1, r0 = d$link$r0(eta),
       zero = zero)
}

# Sum over categories of a_k U_k, by group.
.cat_sum <- function(a, d) {
  Reduce(`+`, lapply(seq_len(d$K), function(k) a[, k] * d$U[[k]]))
}

.cat_score <- function(e, d) {
  colSums(.cat_sum(d$A1 * e$r1 - d$A0 * e$f0 * e$r0, d))
}

# em = TRUE: without the derivative of f_0, the Hessian of the M-step.
.cat_jac <- function(e, d, em = FALSE) {
  d1 <- d$link$d1(e$eta)
  if (!is.null(e$zero)) d1[e$zero] <- 0
  a <- d$A1 * d1 - d$A0 * e$f0 * d$link$d0(e$eta)
  J <- Reduce(`+`, lapply(seq_len(d$K), function(k) crossprod(d$U[[k]], a[, k] * d$U[[k]])))
  if (em) return(J)
  lam <- -(e$r0 + e$r1)
  L <- .cat_sum(e$f0 * lam, d)
  H <- .cat_sum(e$f0 * e$r0, d)
  J - Reduce(`+`, lapply(seq_len(d$K), function(k)
    crossprod(d$U[[k]], (d$A0 * e$f0[, k] * e$r0[, k] * lam[, k]) * d$U[[k]]))) +
    crossprod(H, d$A0 * L)
}

# Log-likelihood of the response indicators given the covariates.
.cat_loglik <- function(e, d) {
  n <- rowSums(d$A1)
  sum(stats::plogis(-e$logO, log.p = TRUE) * n) +
    sum((stats::plogis(e$logO, log.p = TRUE) * d$A0)[d$A0 > 0])
}

# From each start some EM steps, which are slow but stable, and then Newton steps. If
# these fail or end where O_k = 0 is not a solution, more EM steps.
.cat_solutions <- function(d, B, g, control) {
  cc <- d$link
  n <- rowSums(d$A1)[g]
  m <- d$A0[g]
  p0 <- sum(n) / sum(n, m)
  f <- tryCatch(suppressWarnings(stats::glm.fit(
    B, n / (n + m), weights = (n + m) / mean(n + m),
    family = stats::quasibinomial(cc$name)))$coefficients, error = function(e) NULL)
  mar <- c(cc$linkfun(p0), numeric(d$q - 1L))
  st <- list(mar)
  if (!is.null(f) && all(is.finite(f)) && max(abs(f)) < 20) st <- c(st, list(unname(f)))
  if (control$multistart) for (k in seq_len(d$K)) for (s in c(-1.5, 1.5)) {
    e <- matrix(cc$linkfun(p0), nrow(d$X), d$K)
    e[, k] <- e[, k] + s
    st <- c(st, list(unname(qr.coef(qr(do.call(rbind, d$U)), c(e)))))
  }
  sc <- colSums(.cat_sum(d$A1 + d$A0 * d$f1, list(U = lapply(d$U, abs), K = d$K))) + 1e-300
  out <- list()
  for (s in st) {
    x <- s
    for (it in c(10L, 100L, 1000L)) {
      x <- .cat_em(x, d, it)
      if (is.null(x)) break
      r <- .cat_newton(x, d, sc, control)
      if (!is.null(r)) break
    }
    if (is.null(x) || is.null(r)) next
    same <- vapply(out, function(o) max(abs(o$e$f0 - r$e$f0)[d$A0 > 0, ]) < 1e-6, TRUE)
    if (!any(same)) out <- c(out, list(r))
  }
  out[order(-vapply(out, function(o) o$ll, 0))]
}

.cat_em <- function(x, d, it) {
  for (i in seq_len(it)) {
    e <- .cat_eval(x, d)
    s <- .solve_safe(.cat_jac(e, d, em = TRUE), -.cat_score(e, d))
    if (!all(is.finite(s))) return(NULL)
    if (max(abs(s)) < 1e-9) break
    x <- x + s * min(1, 5 / max(abs(s)))
  }
  x
}

.cat_newton <- function(x, d, sc, control) {
  s <- tryCatch(.newton(function(x) .cat_score(.cat_eval(x, d), d),
                        function(x) .cat_jac(.cat_eval(x, d), d), x, scale = sc,
                        tol = control$tol, maxit = control$maxit),
                error = function(e) NULL)
  if (is.null(s) || !all(is.finite(s$par))) return(NULL)
  e <- .cat_eval(s$par, d)
  step <- if (s$conv) .solve_eq(.cat_jac(e, d), .cat_score(e, d))
  if (!is.null(step) && max(abs(unlist(lapply(d$U, `%*%`, step)))) < 1e-4) {
    return(list(g = s$par, e = e, ll = .cat_loglik(e, d), keep = seq_len(d$q),
                iter = s$iter))
  }
  zero <- d$f1 > 0 & d$link$lo(e$eta) < -10
  if (any(zero)) .cat_boundary(s$par, zero, d, sc, control)
}

# Solution with O = 0 for the elements `zero`. They must have a common direction in
# which only their predictors grow. The coefficients that only they determine are left
# out. It is a solution if EM steps from small positive O make these O smaller.
.cat_boundary <- function(x, zero, d, sc, control) {
  U <- do.call(rbind, d$U)
  z <- c(zero)
  use <- z | c(d$f1) > 0
  to <- qr.coef(qr(U[use, , drop = FALSE]), z[use] + 0)
  if (anyNA(to) || max(abs(U[use, , drop = FALSE] %*% to - z[use])) > 1e-6) return(NULL)
  M <- U[use & !z, , drop = FALSE]
  colnames(M) <- seq_len(d$q)
  keep <- setdiff(seq_len(d$q), as.integer(.aliased(M)))
  if (!length(keep)) return(NULL)
  full <- function(b) replace(numeric(d$q), keep, b)
  b0 <- qr.coef(qr(M[, keep, drop = FALSE]), drop(M %*% x))
  s <- tryCatch(.newton(function(b) .cat_score(.cat_eval(full(b), d, zero), d)[keep],
                        function(b) .cat_jac(.cat_eval(full(b), d, zero), d)[keep, keep,
                                                                           drop = FALSE],
                        b0, scale = sc[keep], tol = control$tol, maxit = control$maxit),
                error = function(e) list(conv = FALSE))
  if (!s$conv) return(NULL)
  g <- full(s$par)
  near <- g + to * (8 - min((U %*% g)[z]))
  e <- .cat_eval(near, d)
  up <- .solve_eq(.cat_jac(e, d, em = TRUE), -.cat_score(e, d))
  if (is.null(up) || any((U %*% up)[z] <= 0)) return(NULL)
  e <- .cat_eval(g, d, zero)
  more <- d$f1 > 0 & !zero & d$link$lo(e$eta) < -10
  if (any(more)) return(.cat_boundary(g + to * 20, zero | more, d, sc, control))
  list(g = g, e = e, ll = .cat_loglik(e, d), keep = keep, to = to,
       inf = ifelse(abs(to) > 1e-8, sign(to) * Inf, 0), iter = s$iter)
}

# For the variance of a boundary solution: the solution with O of about 1e-5 instead of
# 0, and the inverse Jacobian of the equations divided by O. These are regular at
# O = 0, and without the bound O >= 0 their solution would be asymptotically normal. The
# parameters are g[keep] and one per set of elements of `zero` that can move alone;
# dividing equation b by O_b changes only the diagonal element b of the Jacobian.
.cat_near <- function(s, d) {
  z <- c(s$e$zero)
  U <- do.call(rbind, d$U)
  use <- z | c(d$f1) > 0
  drop <- setdiff(seq_len(d$q), s$keep)
  M <- U[use & !z, , drop = FALSE]
  N <- diag(d$q)[, drop, drop = FALSE]           # directions that change only `zero`
  N[s$keep, ] <- -qr.coef(qr(M[, s$keep, drop = FALSE]), M[, drop, drop = FALSE])
  W <- U[z, , drop = FALSE] %*% N
  b <- .row_groups(round(W, 8))
  if (max(b) != length(drop)) return(NULL)
  N <- N %*% solve(W[!duplicated(b), , drop = FALSE])
  g <- s$g
  for (i in 1:60) {
    e <- .cat_eval(g, d)
    if (max(d$link$lo(c(e$eta)[z])) < -11) break
    g <- g + 0.5 * s$to
  }
  B <- cbind(diag(d$q)[, s$keep, drop = FALSE], N)
  A <- t(B) %*% .cat_jac(e, d) %*% B
  f <- c((d$A1 * e$r1 - d$A0 * e$f0 * e$r0) * (d$link$d0(e$eta) / e$r0 - e$r0 - e$r1))[z]
  k <- length(s$keep) + seq_along(drop)
  A[cbind(k, k)] <- A[cbind(k, k)] - rowsum(f, b)
  A <- .solve_eq(A, diag(d$q), tol = 0)
  if (is.null(A)) NULL else list(e = e, Ai = B %*% A %*% t(B))
}

# ---- Variances and means --------------------------------------------------

# Contributions of the units to the equations for gamma and, for respondents, those
# they would have made as nonrespondents, both with the effect of estimating f_1.
.cat_parts <- function(e, Ai, d) {
  if (is.null(Ai)) return(NULL)
  i1 <- cbind(d$g1, d$y)
  u1 <- matrix(0, length(d$y), d$q)
  for (k in seq_len(d$K)) u1[d$y == k, ] <- d$U[[k]][d$g1[d$y == k], ]
  h <- lapply(seq_len(d$K), function(k) -e$r0[, k] * d$U[[k]])
  hbar <- Reduce(`+`, lapply(seq_len(d$K), function(k) e$f0[, k] * h[[k]]))
  th <- .cat_theta(h, hbar, e, d)
  q1 <- d$w * e$r1[i1] * u1
  list(Ai = Ai, qR = q1 + th, qRc = d$w0 * hbar[d$g0, , drop = FALSE],
       qD = q1 + th - d$w * hbar[d$g1, , drop = FALSE], u1 = u1, e = e,
       ip = 1 + exp(d$link$lo(e$eta[i1])))
}

# Contributions of respondents to sum_g A0 E_0(h) through the estimate of f_1.
.cat_theta <- function(h, hbar, e, d) {
  k <- seq_len(d$K)
  if (is.null(d$logit)) {
    n <- rowSums(d$A1)
    out <- matrix(0, length(d$y), ncol(hbar))
    for (j in k) {
      i <- d$y == j
      g <- d$g1[i]
      a <- d$A0 * e$f0[, j] / (d$f1[, j] * n)
      out[i, ] <- d$w[i] * a[g] * (h[[j]] - hbar)[g, , drop = FALSE]
    }
    return(out)
  }
  D <- do.call(rbind, lapply(k[-1L], function(j)
    crossprod(d$X, d$A0 * e$f0[, j] * (h[[j]] - hbar))))
  G <- .solve_eq(.cat_info(d$X, d$f1, rowSums(d$A1)), D)
  p <- ncol(d$X)
  out <- matrix(0, length(d$y), ncol(hbar))
  for (j in k[-1L]) {
    r <- d$w * ((d$y == j) - d$f1[cbind(d$g1, j)])
    out <- out + r * (d$X[d$g1, , drop = FALSE] %*%
                        G[(j - 2L) * p + seq_len(p), , drop = FALSE])
  }
  out
}

# Covariance matrix of linearised totals psi = a + c with finite-population parts:
# a are the contributions of the totals themselves, c those of estimated parameters;
# G are the values of the variables minus their means (expectations for
# nonrespondents), V0 the sum of w times their variance. Formulas as in .row_var().
.cat_var <- function(psi1, psi0, c1, c0, G1, G0, V0, psiD, ip, d, des) {
  if (!is.null(des)) {
    return(.des_var(psi1, psi0, psiD, 1 / ip, d, list(n = length(d$w0), rows = d$rows0),
                    des))
  }
  V <- crossprod(psi1) + crossprod(psi0)
  u <- .u(d)
  if (u > 0) {
    X <- crossprod(c1, G1) + crossprod(c0, G0)
    V <- V - u * (crossprod(G1, d$w * G1) + crossprod(G0, d$w0 * G0) - V0 + X + t(X))
  }
  b1 <- .bfac(d$w, d)
  b0 <- .bfac(d$w0, d)
  bb <- sum(b1) + sum(b0)
  if (bb > 1e-8 * d$N) V <- V - tcrossprod(colSums(psi1 * b1) + colSums(psi0 * b0)) / bb
  V
}

.cat_result <- function(out, s, d, x) {
  p0 <- sum(d$A1) / d$N
  l0 <- sum(d$A1) * log(p0) + sum(d$A0) * log1p(-p0)
  scale <- length(x$w) / d$N
  ok <- vapply(s, function(o) 2 * scale * (l0 - o$ll) <= stats::qchisq(0.999, d$q), TRUE)
  coefs <- function(o) if (is.null(o$inf)) o$g else ifelse(o$inf == 0, o$g, o$inf)
  if (length(s) > 1L || !any(ok)) {
    out$roots <- cbind(do.call(rbind, lapply(s, coefs)), vapply(s, function(o) o$ll, 0))
    colnames(out$roots) <- c(x$u_names, "loglik")
  }
  if (!ok[1L]) {
    warning("The solutions found explain who responded worse than a constant response ",
            "rate does, so they are not used; see `roots`.", call. = FALSE)
    return(out)
  }
  if (sum(ok) > 1L) {
    warning("The equations have ", sum(ok), " solutions; see `roots`. The one with ",
            "the largest likelihood of the response indicators is used.", call. = FALSE)
  }
  s <- s[[1L]]
  out$converged <- TRUE
  out$iterations <- s$iter
  out$coefficients[] <- coefs(s)
  if (!is.null(s$inf)) {
    k <- which(colSums(s$e$zero) > 0)
    some <- colSums(!s$e$zero & d$f1 > 0)[k] > 0
    out$boundary <- paste0(d$levels[k], ifelse(some, " (some groups)", ""))
    warning("Boundary solution: all units of ", paste(out$boundary, collapse = ", "),
            " are estimated to respond.", call. = FALSE)
  }
  if (out$options$outcome_model == "logit") d$logit <- TRUE
  o <- if (is.null(s$inf)) list(e = s$e, Ai = .solve_eq(.cat_jac(s$e, d), diag(d$q))) else
    .cat_near(s, d)
  P <- .cat_parts(o$e, o$Ai, d)
  out$d <- d
  out$parts <- P
  f0 <- s$e$f0[d$g0, , drop = FALSE]
  Y1 <- outer(d$y, seq_len(d$K), `==`) + 0
  est <- (colSums(d$w * Y1) + colSums(d$w0 * f0)) / d$N
  out$shares <- stats::setNames(est, d$levels)
  i1 <- cbind(d$g1, d$y)
  out$weights <- d$w * (1 + exp(d$link$lo(s$e$eta[i1])) *
                          (if (is.null(s$inf)) 1 else !s$e$zero[i1]))
  if (is.null(P)) {
    warning("Standard errors are NA: the response model is not, or only weakly, ",
            "identified.", call. = FALSE)
    out$shares_vcov <- matrix(NA_real_, d$K, d$K)
    return(out)
  }
  one <- function(M) matrix(0, nrow(M), ncol(M))
  c1 <- -P$qR %*% t(P$Ai)
  c0 <- -P$qRc %*% t(P$Ai)
  V <- .cat_var(c1, c0, c1, c0, one(c1), one(c0), 0,
                -P$qD %*% t(P$Ai), P$ip, d, x$des)
  if (!is.null(s$inf)) V[s$inf != 0, ] <- V[, s$inf != 0] <- NA_real_
  out$vcov <- V
  # totals of the categories: h_k the indicators, hbar = f_0
  h <- lapply(seq_len(d$K), function(k) matrix(seq_len(d$K) == k, nrow(d$X), d$K, TRUE) + 0)
  e <- P$e
  th <- .cat_theta(h, e$f0, e, d)
  lam <- -(e$r0 + e$r1)
  L <- .cat_sum(e$f0 * lam, d)
  D <- do.call(rbind, lapply(seq_len(d$K), function(k)
    colSums(d$A0 * e$f0[, k] * (lam[, k] * d$U[[k]] - L))))
  W <- t(D %*% P$Ai)
  c1 <- th - P$qR %*% W
  c0 <- -P$qRc %*% W
  G1 <- sweep(Y1, 2L, est)
  G0 <- sweep(f0, 2L, est)
  V0 <- diag(colSums(d$w0 * f0)) - crossprod(f0, d$w0 * f0)
  V <- .cat_var(d$w * G1 + c1, d$w0 * G0 + c0, c1, c0, G1, G0, V0,
                d$w * (Y1 - e$f0[d$g1, , drop = FALSE]) + th - P$qD %*% W, P$ip, d,
                x$des) / d$N^2
  dimnames(V) <- rep(list(d$levels), 2L)
  out$shares_vcov <- V
  out
}

# Shares of all categories for the engine.
.cat_estimates <- function(fit) {
  K <- length(fit$levels)
  if (!fit$converged) return(list(mean = rep(NA_real_, K), se = rep(NA_real_, K)))
  list(mean = unname(fit$shares), se = unname(sqrt(pmax(diag(fit$shares_vcov), 0))),
       vcov = fit$shares_vcov)
}

# Shares of the modelled outcome (columns named <outcome><category>) as above; other
# variables are weighted by w / p.
.mean_categorical <- function(fit, Z) {
  d <- fit$d
  a <- fit$weights
  est <- colSums(a * Z) / sum(a)
  se <- rep(NA_real_, length(est))
  k <- match(colnames(Z), paste0(fit$input$y_name, d$levels))
  own <- !is.na(k)
  est[own] <- fit$shares[k[own]]
  se[own] <- sqrt(pmax(diag(fit$shares_vcov)[k[own]], 0))
  P <- fit$parts
  if (is.null(P)) return(list(est = est, se = se))
  a <- d$w * P$ip
  i1 <- cbind(d$g1, d$y)
  for (j in which(!own)) {
    e <- Z[, j] - est[j]
    W <- -t(P$Ai) %*% crossprod(P$u1, d$w * (P$ip - 1) *
                               (P$e$r1 + P$e$r0)[i1] * e)
    c1 <- -P$qR %*% W
    c0 <- -P$qRc %*% W
    V <- .cat_var(a * e + c1, c0, c1, c0, as.matrix(e), 0 * c0, 0,
                  a * e - P$qD %*% W, P$ip, d, fit$input$des)
    if (is.null(fit$input$des) && .u(d) > 0) {
      # sum_U e^2 and the covariance with nonrespondents from respondents' values
      V <- V + sum((d$w - a) * e^2) +
        2 * sum((P$ip - 1) * ((P$qR - P$qD) %*% W) * e)
    }
    se[j] <- sqrt(max(V, 0)) / sum(a)
  }
  list(est = est, se = se)
}
