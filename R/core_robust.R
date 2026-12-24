# Identification-robust confidence sets (Anderson-Rubin) -------------------

# Totals and calibration variables behind the sets: matrix C (respondents), C0
# (nonrespondents or NULL), totals, which of them come from the sample (own),
# covariance matrix Vt of (N, totals) from other sources; cf: V = C cf; je:
# columns of C outside the span of V.
.ar_vars <- function(object) {
  d <- object$d
  nr <- object$nr
  if (d$method == "mip") {                       # totals of the sample itself
    M <- cbind(d$V, d$X)
    M0 <- cbind(nr$V, nr$X)
    k <- !duplicated(colnames(M))
    M <- M[, k, drop = FALSE]
    M0 <- M0[, k, drop = FALSE]
    k <- setdiff(colnames(M), .aliased(M))
    C <- M[, k, drop = FALSE]
    C0 <- M0[, k, drop = FALSE]
    tot <- colSums(C * d$w) + colSums(C0 * nr$w)
    own <- rep(TRUE, ncol(C))
  } else {
    C <- object$cal$C
    C0 <- nr$Co
    tot <- object$cal$tot
    own <- .is_own(d, colnames(C))
  }
  cf <- qr.coef(qr(C), d$V)
  if (max(abs(d$V - C %*% cf)) > 1e-7 * max(abs(d$V))) {
    stop("The totals of all response-model covariates must be known.")
  }
  M <- cbind(d$V, C)
  colnames(M) <- c(paste0("v:", colnames(d$V)), colnames(C))
  e <- setdiff(colnames(C), c(.aliased(M), colnames(d$V)))
  if (!length(e)) {
    stop("No known total of a covariate outside the response model: ",
         "gamma_y is not identified.")
  }
  if (any(own) && nr$n && is.null(C0) && !is.null(object$design)) .need_own0(NULL, nr)
  list(C = C, C0 = if (nr$n) C0, tot = tot, own = own, cf = as.matrix(cf),
       je = match(e, colnames(C)), Vt = .tv(d, colnames(C)),
       own_N = .is_own(d, "(Intercept)"))
}

# Moments for given gamma_y. With gamma_v solved from the totals of v, the
# remaining moments are
#   h_e = sum_R a_i e_i - T_e       (known totals outside the span of v)
#   T_g = sum_R a_i g_i             (g: target; estimates N times the mean).
# Linearising gamma_v out replaces every variable u by u - B v with
# B = (sum a r1 u v')(sum a r1 v v')^{-1} and adds B T_v. Returned is a function
# of gamma_y with the AR statistic and the mean adjusted for its correlation
# with h_e.
.ar_setup <- function(object) {
  d <- object$d
  nr <- object$nr
  V <- d$V
  w <- d$w
  y <- d$y
  g <- d$g(y)
  u <- .u(d)
  des <- object$design
  z <- .ar_vars(object)
  Vtot <- drop(crossprod(z$cf, z$tot))
  E <- z$C[, z$je, drop = FALSE]
  Etot <- z$tot[z$je]
  L <- ncol(E)
  K <- ncol(z$C)
  off <- if (is.null(d$dX)) 0 else drop(d$X %*% d$dX)
  sc <- pmax(colSums(abs(V) * w), abs(Vtot))
  bR <- .bfac(w, d)
  Bw <- if (nr$n && nr$w_obs) sum(bR) + sum(.bfac(nr$w, d)) else NA_real_
  fixed <- object$sampling != "poisson" && is.null(des)
  any_own <- any(z$own) || z$own_N
  Cw <- t(t(z$C) * z$own)
  C0w <- if (any_own && !is.null(z$C0)) t(t(z$C0) * z$own)
  ie <- seq_len(L)

  at <- function(gy, gv) {
    eta <- function(v) drop(V %*% v) + off + gy * y
    fn <- function(v) colSums(V * (w * d$link$ip(eta(v)))) - Vtot
    jac <- function(v) {
      e <- eta(v)
      -crossprod(V * (w * d$link$ip(e) * d$link$r1(e)), V)
    }
    s <- tryCatch(.newton(fn, jac, gv, scale = sc),
                  error = function(e) list(conv = FALSE))
    if (!s$conv) return(NULL)
    e <- eta(s$par)
    a <- w * d$link$ip(e)
    om <- a * d$link$r1(e)
    if (any(!is.finite(a)) || any(!is.finite(om))) return(NULL)
    B <- .solve_eq(crossprod(V * om, V), crossprod(V * om, cbind(E, g, y)))
    if (is.null(B)) return(NULL)
    ng <- sum(a * g)
    U <- cbind(E, g) - V %*% B[, seq_len(L + 1L), drop = FALSE]
    # coefficients of the totals in the linearised moments
    G <- z$cf %*% cbind(-B[, ie, drop = FALSE], -B[, L + 1L])
    G[cbind(z$je, ie)] <- G[cbind(z$je, ie)] + 1
    Uo <- NULL
    if (any_own) {
      Uo <- Cw %*% G
      if (z$own_N) Uo[, L + 1L] <- Uo[, L + 1L] + ng / d$N
    }
    if (!is.null(des)) {
      U0 <- NULL
      if (any_own && nr$n) {
        U0 <- C0w %*% G
        if (z$own_N) U0[, L + 1L] <- U0[, L + 1L] + ng / d$N
        U0 <- -U0 * nr$w
      }
      W <- .des_var(U * a - (if (any_own) Uo * w else 0), U0, U * a, w / a, d, nr, des)
    } else {
      W <- .two_phase(U, Uo, a, w, u)
      Bbb <- if (is.na(Bw)) sum(bR * a / w) else Bw
      if (fixed && Bbb > 1e-8 * length(w)) {
        bx <- colSums((if (any_own) U - Uo else U) * (a * bR))
        W <- W - tcrossprod(bx) / Bbb
      }
    }
    if (!is.null(z$Vt)) {
      S <- rbind(0, -G)
      if (!z$own_N) S[1L, L + 1L] <- -ng / d$N
      W <- W + t(S) %*% z$Vt %*% S
    }
    h <- colSums(E * a) - Etot
    q <- .solve_eq(W[ie, ie, drop = FALSE], cbind(h, W[ie, L + 1L]))
    if (is.null(q)) return(NULL)
    list(gy = gy, gv = s$par, dgv = -B[, L + 2L], AR = sum(h * q[, 1L]),
         mean = (ng - sum(W[ie, L + 1L] * q[, 1L])) / d$N,
         se = sqrt(max(W[L + 1L, L + 1L] - sum(W[ie, L + 1L] * q[, 2L]), 0)) / d$N,
         ess = sum(a)^2 / sum(a^2))
  }
  ug <- unique(g)
  list(at = at, L = L, instruments = colnames(E),
       sd_y = .partial_sd(y, V, w)[[1L]],
       range = if (length(ug) == 2L) range(ug) else c(-Inf, Inf),
       k = .des_df(des),
       start = c(d$link$linkfun(min(max(sum(w) / d$N, 0.01), 0.99)),
                 rep(0, d$Q - 1L)))
}

# Critical value of a quadratic form of dimension q; with a design, the
# variance is estimated on k degrees of freedom (Hotelling).
.ar_crit <- function(level, q, k) {
  if (is.infinite(k)) return(stats::qchisq(level, q))
  if (k - q + 1 < 1) stop("Too few PSUs for the number of totals.")
  k * q / (k - q + 1) * stats::qf(level, q, k - q + 1)
}
.ar_pval <- function(x, q, k) {
  if (is.infinite(k)) return(stats::pchisq(x, q, lower.tail = FALSE))
  stats::pf(x * (k - q + 1) / (k * q), q, k - q + 1, lower.tail = FALSE)
}

# Union of intervals (rows lower, upper).
.merge_int <- function(m) {
  if (is.null(m) || nrow(m) < 2L) return(m)
  m <- m[order(m[, 1L]), , drop = FALSE]
  out <- m[1L, , drop = FALSE]
  for (i in seq_len(nrow(m))[-1L]) {
    j <- nrow(out)
    if (m[i, 1L] <= out[j, 2L]) out[j, 2L] <- max(out[j, 2L], m[i, 2L]) else
      out <- rbind(out, m[i, ])
  }
  out
}

#' Confidence sets that are valid under weak identification
#'
#' Wald intervals for \eqn{\gamma_y} and for the population mean rely on
#' excluded covariates that predict the outcome well. This function inverts an
#' Anderson-Rubin type test instead, whose level does not depend on their
#' strength. The sets are wide or unbounded when the covariates are weak, which
#' is the correct answer in that case.
#'
#' \strong{Set for \eqn{\gamma_y}.} For each value of \eqn{\gamma_y} the other
#' response parameters are solved from the totals of the response-model
#' covariates. The \eqn{L} remaining known totals are then compared with their
#' estimates. The statistic is asymptotically \eqn{\chi^2_L} at the true value
#' whether or not the totals are informative about \eqn{\gamma_y}. The set
#' contains the values that are not rejected. It uses all known totals, and
#' neither the outcome model nor the point estimate, and is available if the
#' solver of \code{\link{ps_nmar}} did not converge.
#'
#' \strong{Set for the mean.} The mean of the target is added as one more
#' moment, and \eqn{\gamma_y} is removed by minimisation.
#' \code{type = "projection"} compares with \eqn{\chi^2_{L+1}}, which is valid
#' whatever the strength, but conservative. \code{type = "subset"} compares with
#' \eqn{\chi^2_L}. This is asymptotically exact under strong identification.
#' For the linear homoskedastic model Guggenberger et al. (2012) prove that it
#' is also valid under weak identification; here there is only simulation
#' evidence for it.
#'
#' \strong{Linear shadow model.} \code{assume = "shadow"} replaces the model for
#' the response probabilities by the assumption that the population means of the
#' excluded covariates are linear in the response-model covariates and the target
#' variable. This regression can be estimated from the respondents for any
#' response mechanism that satisfies the exclusion restriction. The mean follows
#' by inverting it (Nakano and Hoshino, 2026, with one excluded covariate and
#' none in the response model). The set is unbounded if and only if the
#' excluded covariates are not significantly related to the target. It is
#' often much shorter than the other set if they are weak, because the linear
#' relation is extrapolated to all values of the outcome. Linearity can be
#' tested among respondents (\code{reset}: squares of the target and products
#' with the response-model covariates are added). For a binary target only the
#' products matter.
#'
#' \strong{Range.} For large \eqn{|\gamma_y|} a few respondents carry all the
#' weight and no large-sample test is reliable. The search stops where the
#' effective number of respondents \eqn{(\sum a_i)^2/\sum a_i^2} falls below
#' \code{min_ess}. If the set reaches this limit, the end point is reported as
#' infinite. With weak covariates the set can also consist of separate pieces,
#' some far from the estimate. If such values can be ruled out on substantive
#' grounds, give \code{range}; \eqn{\gamma_y} times the standard deviation of
#' \eqn{y} is the change of the linear predictor per standard deviation.
#'
#' \strong{Several totals.} With \eqn{L > 1} the test also has power against an
#' incorrect response model. An empty set means that the known totals are
#' incompatible with the response model for every \eqn{\gamma_y}. A set can also
#' be small for this reason, so read it together with the J test. When
#' identification is strong, the sets are wider than Wald intervals, the more so
#' the larger \eqn{L}.
#'
#' @param object A \code{ps_nmar} fit, converged or not. For
#'   \code{method = "mip"} the totals of the sample are used.
#' @param level Confidence level.
#' @param type Critical value for the mean, see Details.
#' @param min_ess Smallest effective number of respondents.
#' @param range Optional lower and upper bound for \eqn{\gamma_y}, assumed
#'   known. The level then holds if the true value lies between them.
#' @param assume \code{"response"}: the response model of \code{object} holds;
#'   \code{"shadow"}: the linear shadow model holds, see Details. The other
#'   arguments except \code{level} are then not used, and there is no set for
#'   \eqn{\gamma_y}.
#' @return Object of class \code{"ps_ar"}: \code{gamma_y} and \code{mean}
#'   (matrices with one row per interval), \code{test0} (test of
#'   \eqn{\gamma_y = 0}), \code{min_AR}, \code{df}, \code{limits} (range
#'   searched), \code{curve} (statistic, mean and effective size by
#'   \eqn{\gamma_y}), \code{wald} (for comparison) and \code{first_stage}. With
#'   \code{assume = "shadow"}: \code{mean}, \code{estimate}, \code{se},
#'   \code{relevance} (test that the excluded covariates are unrelated to the
#'   target), \code{reset}, \code{curve}.
#' @references
#' Anderson, T. W. and Rubin, H. (1949). Estimation of the parameters of a
#' single equation in a complete system of stochastic equations. \emph{Annals of
#' Mathematical Statistics}, 20, 46-63.
#'
#' Bucker, M. (2026). The price of a weak shadow variable: inference under
#' nonignorable missingness as relevance vanishes. arXiv:2610.14695.
#'
#' Nakano, R. and Hoshino, T. (2026). Identification-robust inference for a
#' propensity-free mean under nonignorable nonresponse. Manuscript; replication
#' code \doi{10.5281/zenodo.21448636}.
#'
#' Stock, J. H. and Wright, J. H. (2000). GMM with weak identification.
#' \emph{Econometrica}, 68, 1055-1096.
#'
#' Guggenberger, P., Kleibergen, F., Mavroeidis, S. and Chen, L. (2012). On the
#' asymptotic sizes of subset Anderson-Rubin and Lagrange multiplier tests in
#' linear instrumental variables regression. \emph{Econometrica}, 80, 2649-2666.
#' @seealso \code{\link{ps_diagnostics}} for the first-stage F and the J test.
#' @examples
#' set.seed(1)
#' n <- 1000
#' d <- data.frame(age = runif(n, 25, 64), hh = 1 + rpois(n, 1.5))
#' d$y <- 7 + 0.01 * d$age - 0.1 * d$hh + rnorm(n, 0, 0.4)
#' totals <- colSums(model.matrix(~ age + hh, d))
#' d$y[runif(n) > plogis(6.3 - 0.8 * d$y + 0.1 * d$hh)] <- NA
#' fit <- ps_nmar(y ~ age + hh, ~ hh, data = d, pop_totals = totals)
#' s <- ps_ar(fit)
#' s
#' plot(s)
#' @noRd
ps_ar <- function(object, level = 0.95, type = c("projection", "subset"),
                  min_ess = 30, range = NULL, assume = c("response", "shadow")) {
  if (!inherits(object, "ps_nmar")) stop("`object` must be a ps_nmar fit.")
  type <- match.arg(type)
  assume <- match.arg(assume)
  if (assume == "shadow") {
    if (!is.null(range)) stop("`range` refers to gamma_y, which assume = ",
                              "\"shadow\" does not use.")
    s <- .shadow_set(object, level)
    est <- c(gamma_y = NA_real_, mean = s$estimate)
    out <- c(s[c("mean", "instruments", "relevance", "reset", "min_AR", "curve", "se")],
             list(assume = assume, level = level, df = s$L,
                  crit = c(gamma_y = NA_real_, mean = s$crit), estimate = est,
                  fit = if (object$converged)
                    c(Y1 = object$estimates[["Y1"]], se = object$se[["Y1_sandwich"]]),
                  ynm = object$ynm))
    class(out) <- "ps_ar"
    return(out)
  }
  if (!is.null(range) && (!is.numeric(range) || length(range) != 2L ||
                          anyNA(range) || range[1L] >= range[2L])) {
    stop("`range` must contain a lower and a larger upper bound.")
  }
  st <- .ar_setup(object)
  L <- st$L
  cg <- .ar_crit(level, L, st$k)
  cm <- .ar_crit(level, if (type == "subset") L else L + 1L, st$k)

  # ---- curve: from gamma_y = 0 outwards ----
  zero <- st$at(0, st$start)
  if (is.null(zero)) {
    stop("The totals of the response-model covariates cannot be reproduced ",
         "with response probabilities below 1.")
  }
  if (zero$ess < min_ess) {
    stop("The effective number of respondents is ", round(zero$ess), " at gamma_y = 0, ",
         "below `min_ess`.")
  }
  near <- function(P, g) {                     # solve at g from a solved point
    p <- P[[which.min(abs(vapply(P, `[[`, 0, "gy") - g))]]
    st$at(g, p$gv + (g - p$gy) * p$dgv)
  }
  step <- 0.05 / st$sd_y
  P <- list(zero)
  for (s in c(-1, 1)) {
    p <- zero
    for (i in 1:400) {
      g1 <- p$gy + s * step
      p1 <- st$at(g1, p$gv + (g1 - p$gy) * p$dgv)
      if (is.null(p1) || p1$ess < min_ess) {   # locate the limit by bisection
        lo <- p$gy
        hi <- g1
        for (j in 1:12) {
          m <- (lo + hi) / 2
          pm <- st$at(m, p$gv + (m - p$gy) * p$dgv)
          if (is.null(pm) || pm$ess < min_ess) hi <- m else {
            lo <- m
            p <- pm
          }
        }
        if (p$gy != P[[length(P)]]$gy) P <- c(P, list(p))
        break
      }
      P <- c(P, list(p1))
      p <- p1
    }
  }
  P <- P[order(vapply(P, `[[`, 0, "gy"))]
  open <- c(TRUE, TRUE)                        # limits set by the data
  if (!is.null(range)) {
    gs <- vapply(P, `[[`, 0, "gy")
    if (range[1L] >= max(gs) || range[2L] <= min(gs)) {
      stop("Too few effective respondents for every gamma_y in `range`.")
    }
    ends <- lapply(range[range > min(gs) & range < max(gs)], function(g) near(P, g))
    open <- c(range[1L] <= min(gs), range[2L] >= max(gs))
    P <- c(P[gs > range[1L] & gs < range[2L]], ends)
    P <- P[order(vapply(P, `[[`, 0, "gy"))]
  }
  fld <- function(n) vapply(P, `[[`, 0, n)
  curve <- data.frame(gamma_y = fld("gy"), AR = fld("AR"), mean = fld("mean"),
                      se = fld("se"), ess = fld("ess"))
  n <- nrow(curve)
  AR <- function(g) near(P, g)$AR

  # minimum of the curve: a set may lie between two grid points
  i <- which.min(curve$AR)
  br <- curve$gamma_y[c(max(i - 1L, 1L), min(i + 1L, n))]
  o <- stats::optimize(AR, br, tol = 1e-6 * step)
  if (o$objective < curve$AR[i]) {
    P <- c(P, list(near(P, o$minimum)))
    P <- P[order(vapply(P, `[[`, 0, "gy"))]
    curve <- data.frame(gamma_y = fld("gy"), AR = fld("AR"), mean = fld("mean"),
                        se = fld("se"), ess = fld("ess"))
    n <- nrow(curve)
  }

  # ---- values of gamma_y with AR <= cr ----
  accept <- function(cr) {
    ok <- curve$AR <= cr
    if (!any(ok)) return(NULL)
    r <- rle(ok)
    last <- cumsum(r$lengths)
    first <- last - r$lengths + 1L
    cut <- function(i) stats::uniroot(function(g) AR(g) - cr, curve$gamma_y[i + 0:1],
                                      f.lower = curve$AR[i] - cr,
                                      f.upper = curve$AR[i + 1L] - cr,
                                      tol = 1e-6 * step)$root
    t(vapply(which(r$values), function(j) {
      c(if (first[j] == 1L) curve$gamma_y[1L] else cut(first[j] - 1L),
        if (last[j] == n) curve$gamma_y[n] else cut(last[j]))
    }, numeric(2L)))
  }
  set_g <- accept(cg)
  lim <- curve$gamma_y[c(1L, n)]
  if (!is.null(set_g)) {
    if (open[1L]) set_g[set_g[, 1L] == lim[1L], 1L] <- -Inf
    if (open[2L]) set_g[set_g[, 2L] == lim[2L], 2L] <- Inf
    colnames(set_g) <- c("lower", "upper")
  }

  # ---- image for the mean ----
  set_m <- NULL
  acc <- accept(cm)
  for (j in seq_len(NROW(acc))) {
    end <- function(g, s) {
      p <- near(P, g)
      p$mean + s * sqrt(max(cm - p$AR, 0)) * p$se
    }
    gs <- sort(unique(c(acc[j, ], curve$gamma_y[curve$gamma_y > acc[j, 1L] &
                                                  curve$gamma_y < acc[j, 2L]])))
    ext <- vapply(c(-1, 1), function(s) {
      v <- s * vapply(gs, end, 0, s = s)
      i <- which.max(v)
      b <- gs[c(max(i - 1L, 1L), min(i + 1L, length(gs)))]
      if (b[1L] == b[2L]) return(s * v[i])
      s * max(v[i], stats::optimize(function(g) s * end(g, s), b, maximum = TRUE,
                                    tol = 1e-4 * step)$objective)
    }, 0)
    # beyond the limits of the search the mean continues in this direction
    if (open[1L] && acc[j, 1L] == lim[1L]) {
      i <- if (curve$mean[1L] < curve$mean[2L]) 1L else 2L
      ext[i] <- st$range[i]
    }
    if (open[2L] && acc[j, 2L] == lim[2L]) {
      i <- if (curve$mean[n] < curve$mean[n - 1L]) 1L else 2L
      ext[i] <- st$range[i]
    }
    set_m <- rbind(set_m, pmin(pmax(ext, st$range[1L]), st$range[2L]))
  }
  set_m <- .merge_int(set_m)
  if (!is.null(set_m)) colnames(set_m) <- c("lower", "upper")

  # ---- Wald intervals of the fit ----
  z <- stats::qt((1 + level) / 2, st$k)
  wald <- matrix(NA_real_, 2L, 2L, dimnames = list(c("gamma_y", "mean"),
                                                   c("lower", "upper")))
  est <- c(gamma_y = NA_real_, mean = NA_real_)
  if (object$converged) {
    nx <- length(object$xi)
    est[] <- c(object$xi[[nx]], object$estimates[["Y1"]])
    if (!is.null(object$vcov)) {
      wald[1L, ] <- est[[1L]] + c(-z, z) * sqrt(object$vcov[nx, nx])
      wald[2L, ] <- est[[2L]] + c(-z, z) * object$se[["Y1_sandwich"]]
    }
  }
  out <- list(gamma_y = set_g, mean = set_m, assume = assume, type = type, level = level,
              df = L, crit = c(gamma_y = cg, mean = cm),
              instruments = st$instruments,
              test0 = c(AR = zero$AR, p.value = .ar_pval(zero$AR, L, st$k)),
              min_AR = min(curve$AR), limits = lim, min_ess = min_ess, range = range,
              curve = curve, estimate = est, wald = wald,
              first_stage = if (object$converged) .first_stage(object),
              ynm = object$ynm)
  class(out) <- "ps_ar"
  out
}

#' @exportS3Method
#' @noRd
print.ps_ar <- function(x, digits = 4L, ...) {
  int <- function(m) if (is.null(m)) "empty" else
    paste0("(", signif(m[, 1L], digits), ", ", signif(m[, 2L], digits), ")",
           collapse = " and ")
  cat("Identification-robust ", 100 * x$level, "% confidence sets ",
      "(Anderson-Rubin)\n\n", sep = "")
  if (identical(x$assume, "shadow")) return(.print_shadow(x, int, digits))
  cat("Known totals outside the response model (", x$df, "): ",
      paste(x$instruments, collapse = ", "), "\n", sep = "")
  if (!is.null(x$first_stage)) {
    cat("First-stage F = ", signif(x$first_stage$F, 3L), "\n", sep = "")
  }
  w <- function(i) if (anyNA(x$wald[i, ])) "not available" else int(x$wald[i, , drop = FALSE])
  cat("\n                     robust                     Wald\n")
  cat(sprintf("gamma_y     %-30s %s\n", int(x$gamma_y), w(1L)))
  cat(sprintf("mean        %-30s %s\n", int(x$mean), w(2L)))
  if (!is.null(x$range)) {
    cat("gamma_y restricted to [", signif(x$range[1L], 3L), ", ",
        signif(x$range[2L], 3L), "]\n", sep = "")
  }
  cat("\nTest of gamma_y = 0: AR = ", signif(x$test0[["AR"]], 3L), ", df = ", x$df,
      ", p = ", format.pval(x$test0[["p.value"]], 2L), "\n", sep = "")
  inf <- function(m) !is.null(m) && any(is.infinite(m))
  if (inf(x$gamma_y) || inf(x$mean)) {
    cat("Infinite end point: not rejected up to the limit of the search, gamma_y in (",
        paste(signif(x$limits, 3L), collapse = ", "),
        "),\nbeyond which fewer than ", x$min_ess, " effective respondents remain.\n",
        sep = "")
  }
  if (NROW(x$gamma_y) > 1L) {
    cat("Separate pieces: little information about gamma_y. Values that can be ",
        "ruled out\ncan be excluded with `range`.\n", sep = "")
  }
  if (is.null(x$gamma_y)) {
    cat("Empty set: the known totals contradict the response model at every ",
        "gamma_y (smallest AR ", signif(x$min_AR, 3L), ").\n", sep = "")
  }
  if (x$type == "subset") {
    cat("Set for the mean: subset critical value (no proof under weak ",
        "identification).\n", sep = "")
  }
  invisible(x)
}

.print_shadow <- function(x, int, digits) {
  f <- function(p) if (p < 0.001) "p < 0.001" else paste("p =", signif(p, 3L))
  cat("Linear shadow model: E(", paste(x$instruments, collapse = ", "),
      " | v, target) linear;\nno model for the response probabilities\n\n", sep = "")
  cat("mean        ", int(x$mean), "\nestimate    ", signif(x$estimate[["mean"]], digits + 1L),
      if (!is.na(x$se)) paste0("  (s.e. ", signif(x$se, digits), ")"), "\n", sep = "")
  if (!is.null(x$fit)) {
    cat("Y1 of the response model: ", signif(x$fit[["Y1"]], digits + 1L), "  (s.e. ",
        signif(x$fit[["se"]], digits), ")\n", sep = "")
  }
  r <- x$relevance
  cat("\nRelevance of the excluded covariates: ", signif(r[["statistic"]], 3L), ", df = ",
      r[["df"]], ", ", f(r[["p.value"]]), "\n", sep = "")
  if (!is.null(x$reset)) {
    cat("Linearity among respondents (RESET): ", signif(x$reset[["statistic"]], 3L),
        ", df = ", x$reset[["df"]], ", ", f(x$reset[["p.value"]]), "\n", sep = "")
    if (x$reset[["p.value"]] < 0.05) {
      cat("Linearity is rejected: do not use this set.\n")
    }
  }
  if (is.null(x$mean)) {
    cat("Empty set: the totals contradict the linear shadow model (smallest AR ",
        signif(x$min_AR, 3L), ").\n", sep = "")
  } else if (any(is.infinite(x$mean))) {
    cat("Unbounded set: the excluded covariates may be irrelevant.\n")
  }
  invisible(x)
}

#' Plot the Anderson-Rubin statistic
#'
#' The statistic as a function of \eqn{\gamma_y} (or, with
#' \code{assume = "shadow"}, of the mean), with the critical value
#' (dashed). The confidence set is the part of the axis where the curve lies
#' below the line, drawn as a thick segment.
#'
#' @param x A \code{ps_ar} object.
#' @param xlab,ylab,ylim Axis labels and limits.
#' @param col Colour.
#' @param ... Further arguments of \code{\link[graphics]{plot.default}}.
#' @return \code{x}, invisibly.
#' @exportS3Method
#' @noRd
plot.ps_ar <- function(x, xlab = expression(gamma[y]), ylab = "AR statistic",
                       ylim = NULL, col = "#1f5a99", ...) {
  x0 <- x
  k <- x$curve
  if (identical(x$assume, "shadow")) {
    b <- x$mean[is.finite(x$mean)]
    e <- x$estimate[["mean"]]
    xl <- range(c(b, e)) + c(-0.6, 0.6) * max(diff(range(c(b, e))), 1e-3 * abs(e))
    k <- k[k$mean >= xl[1L] & k$mean <= xl[2L], ]
    names(k)[1L] <- "gamma_y"
    x$crit[["gamma_y"]] <- x$crit[["mean"]]
    x$gamma_y <- x$mean
    x$limits <- xl
    x$estimate[["gamma_y"]] <- e
    if (missing(xlab)) xlab <- "Population mean"
  }
  if (is.null(ylim)) ylim <- c(0, min(max(k$AR), 4 * x$crit[["gamma_y"]]))
  graphics::plot(k$gamma_y, k$AR, type = "l", lwd = 2, col = col, xlab = xlab,
                 ylab = ylab, ylim = ylim, ...)
  graphics::abline(h = x$crit[["gamma_y"]], lty = 2, col = "grey40")
  if (!is.null(x$gamma_y)) {
    m <- pmin(pmax(x$gamma_y, x$limits[1L]), x$limits[2L])
    graphics::segments(m[, 1L], ylim[1L], m[, 2L], ylim[1L], lwd = 6, col = col)
  }
  if (is.finite(x$estimate[["gamma_y"]])) {
    graphics::points(x$estimate[["gamma_y"]], ylim[1L], pch = 19, cex = 1.1)
  }
  invisible(x0)
}
