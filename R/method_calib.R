# Calibration weighting ----------------------------------------------------
#
# gamma solves M {sum_R a_i c_i - T} = 0 with M a (parameters x totals) matrix:
#   "gmm":        M = H'V^{-1}, H the derivative and V the variance of the
#                 calibration equations (Chang and Kott, 2008);
#   "regression": M = B', B the coefficients of the regression of u on c among
#                 respondents, so that calibration is to predictions of u (Kott
#                 and Liao, 2017, eq. 11).
# "gmm" is the default: in simulations its mean squared error was the same or
# smaller, and "regression" often had several solutions with skewed outcomes. Its
# bias is a little larger.
# With as many totals as parameters both solve the equations exactly. The
# equations have mean zero at the true gamma, so estimating M does not change
# the first-order variance.

.method_calib <- function() {
  list(label = "calibration weighting", needs = "calib", fit = .fit_calib,
       mean = .mean_calib)
}

.fit_calib <- function(x, control, reduce = c("gmm", "regression")) {
  reduce <- match.arg(reduce)
  o <- .calib_design(x)
  d <- o$d
  q <- ncol(x$U)
  exact <- ncol(d$Cmat) == q
  if (exact || reduce == "regression") {
    d$M <- if (exact) diag(q) else unname(t(qr.coef(qr(d$Cmat), x$U)))
    one <- function(g) .gamma_reduced(g, d, control)
  } else {
    one <- function(g) .gamma_ck(g, d, control)
  }
  s <- .solve_starts(one, d, control)
  .calib_result(s, d, o$nr, x, list(reduce = if (exact) "none" else reduce))
}

# Solution of the equations M {sum_R a_i c_i - T} = 0 for a given matrix d$M.
.gamma_reduced <- function(g, d, ctl) {
  sc <- colSums(abs(d$Cmat %*% t(d$M)) * d$w) + abs(drop(d$M %*% d$Ctot)) + 1e-300
  s <- .newton(function(x) drop(d$M %*% .h_cal(x, d)),
               function(x) d$M %*% .h_jac_gamma(x, d), g, scale = sc,
               tol = ctl$tol, maxit = ctl$maxit)
  list(xi = s$par, conv = s$conv, iter = s$iter)
}

# Design object `d` of core_model.R and nonrespondents `nr` with an empty
# outcome model (P = D = 0, model = "none"). The core's response predictor is
# V gamma_v + y gamma_y, so U is stored as V = U without its last column and
# y = the last column.
.calib_design <- function(x) {
  R <- x$R
  q <- ncol(x$U)
  own <- if (length(x$own)) x$own
  d <- list(X = matrix(0, sum(R), 0L), V = x$U[, -q, drop = FALSE], y = x$U[, q],
            w = x$w[R], rows = which(R), P = 0L, D = 0L, Q = q - 1L, N = x$N,
            method = "chang_kott", model = "none", link = x$link, el = FALSE,
            own = own, TV = x$TV, Cmat = x$C[R, , drop = FALSE],
            Ctot = unname(x$tot), c_names = colnames(x$C),
            typ = 1 / pmax(sqrt(colMeans(x$U^2)), 1e-300))
  if (x$variance == "superpopulation") d$u <- 0
  if (is.null(x$des)) {
    d$Bbb <- if (anyNA(x$w) || all(R)) NA_real_ else sum(.bfac(x$w, d))
  }
  C0 <- x$C[!R, , drop = FALSE]
  C0[, !colnames(C0) %in% own] <- 0
  nr <- list(n = sum(!R), rows = which(!R), X = matrix(0, sum(!R), 0L), V = NULL,
             w = x$w[!R], cov_obs = FALSE, w_obs = any(!R) && !anyNA(x$w[!R]),
             Co = if (length(own)) C0)
  list(d = d, nr = nr)
}

# Result of a method that solves calibration equations for gamma.
.calib_result <- function(s, d, nr, x, options = NULL) {
  out <- list(coefficients = stats::setNames(s$xi, x$u_names),
              converged = s$converged, iterations = s$iterations, roots = s$roots,
              instruments = setdiff(colnames(x$C), x$u_names), options = options,
              d = d, nr = nr)
  if (!s$converged) return(out)
  out$weights <- .a_obs(s$xi, d)
  if (isFALSE(x$se)) return(out)                 # standard errors not wanted
  P <- .sand_parts(s$xi, d, nr, x$des)
  if (is.null(P)) {
    warning("Singular Jacobian: the response model is not, or only weakly, ",
            "identified. Standard errors are NA.", call. = FALSE)
    return(out)
  }
  V <- P$Ai %*% P$B %*% t(P$Ai)
  if (!is.null(P$Vt)) V <- V + P$dT %*% P$Vt %*% t(P$dT)
  out$vcov <- V
  out$parts <- P
  out
}

# Means weighted by w / p. With e = z - mean, the row of the core for the total of
# e is used, so the estimated size of the population is taken into account.
.mean_calib <- function(fit, Z) {
  a <- fit$weights
  est <- colSums(a * Z) / sum(a)
  se <- rep(NA_real_, length(est))
  if (!is.null(fit$parts)) for (j in seq_along(est)) {
    d <- fit$d
    e <- Z[, j] - est[j]
    d$g <- function(y) e
    r <- .row_Y1(unname(fit$coefficients), d, fit$nr, a)
    se[j] <- sqrt(max(.row_var(fit$parts, r, d, fit$nr, fit$input$des), 0)) / sum(a)
  }
  list(est = est, se = se)
}

# Solve from response at random and from starts with positive and negative
# effects of every variable that is not a calibration variable. Distinct
# solutions are reported and the first one found is used. The smallest distance
# h'V^{-1}h between weighted and given totals is no good criterion: with a skewed
# outcome a solution with a strong effect of y puts much weight on few units, and
# the large V makes the distance small. The two rules differed in 111 of 12312
# simulated fits, and the first solution was closer to the true mean in all of them.
.solve_starts <- function(one, d, control) {
  U <- cbind(d$V, d$y)
  q <- ncol(U)
  p0 <- min(max(sum(d$w) / d$N, 0.01), 0.99)
  g0 <- c(d$link$linkfun(p0), numeric(q - 1L))
  starts <- list(g0)
  if (!is.null(control$start)) starts <- c(list(control$start), starts)
  if (control$multistart) {
    r2 <- colSums(stats::lm.fit(d$Cmat, U)$residuals^2) > 1e-8 * colSums(U^2)
    for (j in which(r2)) for (k in c(-1, 1, -2, 2)) {
      g <- g0
      g[j] <- k / stats::sd(U[, j])
      g[1L] <- g0[1L] - g[j] * mean(U[, j])
      starts <- c(starts, list(g))
    }
  }
  f <- lapply(starts, one)
  ok <- vapply(f, `[[`, TRUE, "conv")
  if (!any(ok)) {
    return(list(xi = f[[1L]]$xi, converged = FALSE, iterations = f[[1L]]$iter))
  }
  f <- f[ok]
  sols <- list()
  for (s in f) {
    same <- vapply(sols, function(o) max(abs(o$xi - s$xi) / pmax(abs(o$xi), d$typ)) <
                     1e-5, TRUE)
    if (!any(same)) sols <- c(sols, list(s))
  }
  roots <- NULL
  if (length(sols) > 1L) {
    roots <- do.call(rbind, lapply(sols, `[[`, "xi"))
    warning("The calibration equations have ", length(sols), " solutions; see ",
            "`roots`. The one found ", if (!ok[1L]) "first" else
              if (is.null(control$start)) "from response at random" else
                "from `start`", " is used.", call. = FALSE)
  }
  list(xi = sols[[1L]]$xi, converged = TRUE, iterations = sols[[1L]]$iter,
       roots = roots)
}

# Test of the totals beyond the number of parameters: h'V^{-1}h at the
# Chang-Kott solution, chi-squared if the response model is correct.
.calib_test <- function(fit) {
  o <- list(d = fit$d, xi = fit$coefficients, control = fit$control,
            nr = fit$nr, design = fit$input$des,
            cal = list(C = fit$d$Cmat, tot = fit$d$Ctot))
  .j_test(o)[c("J", "df", "p.value", "note")]
}
