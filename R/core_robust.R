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
    fn <- function(v) drop(crossprod(V, w * d$link$ip(eta(v)))) - Vtot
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
    h <- drop(crossprod(E, a)) - Etot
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

# The same with the outcome model of method_exptilt(), also without instruments. With
# pi(z) = P(R = 1 | z) from both models (method_exptilt_model.R), sum (R - pi) u(z) has mean
# zero at the true value for any function u. For given gamma_y, u = v gives gamma_v, and one
# more function tests gamma_y:
#   h(z) = -log E_1{exp(-gamma_y y) | z} / gamma_y,  E_1(y | z) for gamma_y = 0,
# with a logit link the difference between gamma_y and response at random. It uses no
# estimate of gamma_y, on which the level of the test would then depend.
.ar_setup_outcome <- function(object) {
  d <- object$d
  nr <- object$nr
  des <- object$design
  d$memo <- d$score <- NULL
  f <- d$fam$fit(d$X, d$y, d$m)
  if (!f$conv) stop("No convergence of the outcome model.", call. = FALSE)
  prof <- .ml_profile(d, f$phi)
  p <- length(f$phi) + d$Q + 1L
  o <- seq_len(p - 1L)
  it <- .idx_theta(d)
  X <- rbind(d$X, d$X0)
  V <- rbind(d$V, d$V0)
  R <- rep(c(TRUE, FALSE), c(nrow(d$V), nrow(d$V0)))
  m <- .ml_m(d)
  St <- .jac_glm(c(f$phi, numeric(d$Q + 1L)), d)[, it, drop = FALSE]
  sub <- function(k, i) lapply(k, function(z) if (is.matrix(z)) z[i, , drop = FALSE] else z[i])

  at <- function(gy, gv) {
    s <- prof(gy, gv)
    if (is.null(s)) return(NULL)
    k <- s$k
    h <- if (abs(gy) * stats::sd(d$y) < 1e-4) rowSums(k$W1 * k$Y) else {
      l <- log(k$W1) - gy * k$Y
      top <- .rmax(l)
      -(top + log(rowSums(exp(l - top)))) / gy
    }
    u <- cbind(V, h)
    A <- rbind(cbind(St, matrix(0, length(it), d$Q + 1L)),
               .ml_jac(s, u, d, X, V, m, .split(s$xi, d)$disp))
    Ao <- .solve_eq(A[o, o], diag(p - 1L))
    if (is.null(Ao)) return(NULL)
    Ai <- matrix(0, p, p)                        # gamma_y is given
    Ai[o, o] <- Ao
    q <- u * (m * (R - s$pi))
    d$score <- list(q = function(xi, e) list(    # e$X0: covariates of nonrespondents, or of
      R = q[R, , drop = FALSE],                  # respondents if they had not responded
      Rc = if (identical(e$X0, d$X)) -(u * (m * s$pi))[R, , drop = FALSE] else
        q[!R, , drop = FALSE]))
    P <- .sand_parts(s$xi, d, nr, des, Ai = Ai)
    r <- .row_Y2(s$xi, d, nr, .mom_Rc(s$xi, d, k = sub(k, !R)),
                 .mom_Rc(s$xi, d, k = sub(k, R))$m0)
    l <- c(-A[p, o] %*% Ao, 1)
    h1 <- sum(q[, d$Q + 1L])
    W <- drop(l %*% P$B %*% l)
    L <- drop(r$D %*% Ai)
    P$Ai <- diag(p)
    var <- function(L) .row_var(P, replace(r, "D", list(L)), d, nr, des)
    v0 <- var(L)
    if (!isTRUE(v0 > 0 && W > 0)) return(NULL)
    b <- sqrt(v0 / W)
    cv <- (2 * v0 - var(L + b * l)) / (2 * b)    # covariance of the mean and h1
    a <- .a_obs(s$xi, d)
    list(gy = gy, gv = s$gv, dgv = s$dgv, AR = h1^2 / W, mean = r$est - cv / W * h1 / d$N,
         se = sqrt(max(v0 - cv^2 / W, 0)) / d$N, ess = sum(a)^2 / sum(a^2))
  }
  # Values of nonrespondents that the distribution allows, for unbounded sets
  low <- if (d$fam$name == "gaussian") -Inf else 0
  up <- if (d$fam$name == "binomial") 1 else Inf
  list(at = at, L = 1L, instruments = "E(y | x)", sd_y = .partial_sd(d$y, d$V, d$w)[[1L]],
       range = (sum(d$w * d$y) + (d$N - sum(d$w)) * c(low, up)) / d$N, k = .des_df(des),
       start = c(d$link$linkfun(min(max(sum(d$w) / d$N, 0.01), 0.99)), rep(0, d$Q - 1L)))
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

#' Confidence intervals that are valid with weak instruments
#'
#' The usual intervals of the mean and of the effect of the outcome on response need
#' instruments that predict the outcome well. The sets of this function are valid whatever
#' their strength (test of Anderson and Rubin, 1949). With weak instruments they are wide or
#' unbounded, which is the correct answer then.
#'
#' @details
#' \strong{Set for the effect of the outcome.} For each value of the coefficient
#' \eqn{\gamma_y} of the outcome in the response model, the other coefficients are solved
#' from the totals of the response covariates. The \eqn{L} other totals are then compared
#' with their estimates. The set contains the values that this test does not reject. It uses
#' no outcome model and no point estimate, so it is available also if \code{\link{nmar}} found
#' no solution.
#'
#' \strong{Set for the mean.} \code{type = "projection"} uses the critical value of
#' \eqn{\chi^2_{L+1}}. It is always valid but conservative. \code{type = "subset"} uses
#' \eqn{\chi^2_L}, which is exact for large samples and strong instruments. For weak ones it
#' is proved for linear models only (Guggenberger et al., 2012), here there is only evidence
#' from simulations.
#'
#' \strong{Assumptions.} The response model is correct, including the link and the
#' instruments. Weak instruments are covered, wrong ones are not: see
#' \code{\link{nmar_sensitivity}} for these.
#'
#' \strong{Other assumption, \code{assume = "shadow"}.} There is no model for the response
#' probabilities. Instead the expected values of the instruments in the population are linear
#' in the outcome and the response covariates (Nakano and Hoshino, 2026, for one instrument
#' and no covariates). Instruments must still not affect response given the outcome and these
#' covariates. The set is often shorter, because the linear relation is extrapolated to all
#' values of the outcome. The linear relation is tested among respondents
#' (\code{reset}).
#'
#' \strong{With the outcome model, \code{assume = "outcome"},} for \code{\link{method_exptilt}}.
#' For each value of \eqn{\gamma_y} the outcome model of respondents and the response model
#' give the response probability of every unit given its covariates. The set contains the values
#' for which these probabilities agree with the units that responded. Both models must be correct,
#' but no instrument is needed, and no total. This is the default for results with
#' \code{identification = "model"}. The test always has one degree of freedom. In simulations
#' with 500 and 2000 units and count, gamma, exponential and binary outcomes, the test
#' accepted the true \eqn{\gamma_y} in 92--98\% of samples (300 for each of 48 cases), also if
#' the covariate was not related to the outcome. For skewed outcomes the upper end of the mean
#' is often infinite: a gamma distribution allows very large values of nonrespondents, unless
#' \code{range} excludes a response probability that falls with the outcome.
#'
#' \strong{Simulations.} With 1000 units, 60\% response and 400 samples for each case, the 95\%
#' sets covered the true mean and the true coefficient in 94--99\% of the samples, for strong,
#' weak and useless instruments. The usual interval of the mean covered it in 94\% with strong or
#' weak instruments, but in 76\% if the instrument was not related to the outcome (samples without
#' a solution left out).
#'
#' \strong{Range.} With a very strong effect of the outcome a few respondents carry all the
#' weight, and no large-sample test is reliable. The search ends where the effective number of
#' respondents falls below \code{min_ess}, or with \code{assume = "outcome"} where the
#' expected mean of nonrespondents leaves the range of the data by more than its width. If the set reaches this limit, its end is reported
#' as infinite. If the set has separate pieces and some values can be excluded from subject
#' knowledge, give \code{range}. \eqn{\gamma_y} times the standard deviation of the outcome is
#' the change of the linear predictor per standard deviation.
#'
#' \strong{Several extra totals.} The test then also has power against a wrong response model.
#' An empty set means that no value of \eqn{\gamma_y} fits the totals. A very short one can
#' have the same reason, so read it together with the J test of
#' \code{\link{nmar_diagnostics}}.
#'
#' \strong{Estimate outside the set.} \code{\link{method_exptilt}} and
#' \code{\link{method_selection}} use an outcome model, the set does not. With weak instruments
#' their estimate depends mostly on the form of this model. If the estimate lies outside the
#' set, the two sources of information contradict each other: an instrument affects response
#' directly, or one of the models has a wrong form. The result says so, and \code{test_fit} is
#' the test. With correct models this happened in 2\% of 240 simulated samples.
#'
#' @param object Result of \code{\link{nmar}} with \code{\link{method_calib}},
#'   \code{\link{method_el}}, \code{\link{method_exptilt}} or \code{\link{method_selection}}
#'   (not \code{"heckman"}), with or without a solution. If the method uses no totals, those
#'   of the sample are taken.
#' @param level Confidence level.
#' @param type Critical value for the mean, see Details.
#' @param min_ess Smallest effective number of respondents, for \code{assume = "response"}.
#' @param range Optional lower and upper bound of \eqn{\gamma_y}. The level then holds if the
#'   true value lies between them.
#' @param assume \code{"response"}: the response model of the fit; \code{"outcome"}: also its
#'   outcome model; \code{"shadow"}: see Details. For the latter only \code{level} is used, and
#'   there is no set for \eqn{\gamma_y}.
#' @return Object of class \code{"nmar_weak_ci"}: \code{mean} and \code{gamma_y} (matrices with one
#'   row per interval), \code{estimate} and \code{wald} (estimates and usual intervals of the
#'   fit), \code{test0} (test that the outcome does not affect response),
#'   \code{test_fit} (the test at the estimate of the fit), \code{min_AR},
#'   \code{df}, \code{limits} (range searched), \code{curve} and \code{first_stage}. With
#'   \code{assume = "shadow"}: \code{mean}, \code{estimate}, \code{se}, \code{relevance} (test
#'   that the instruments are unrelated to the outcome), \code{reset} and \code{curve}.
#' @references
#' Anderson, T. W., and Rubin, H. (1949). Estimation of the parameters of a single equation in
#' a complete system of stochastic equations. The Annals of Mathematical Statistics, 20(1),
#' 46--63. \doi{10.1214/aoms/1177730090}
#'
#' \enc{Bücker}{Buecker}, M. (2026). The price of a weak shadow variable: inference under
#' nonignorable missingness as relevance vanishes. arXiv:2610.14695.
#'
#' Guggenberger, P., Kleibergen, F., Mavroeidis, S., and Chen, L. (2012). On the asymptotic
#' sizes of subset Anderson-Rubin and Lagrange multiplier tests in linear instrumental
#' variables regression. Econometrica, 80(6), 2649--2666. \doi{10.3982/ECTA8953}
#'
#' Nakano, R., and Hoshino, T. (2026). Identification-robust inference for a propensity-free
#' mean under nonignorable nonresponse. Manuscript, replication code
#' \doi{10.5281/zenodo.21448636}.
#'
#' Stock, J. H., and Wright, J. H. (2000). GMM with weak identification. Econometrica, 68(5),
#' 1055--1096. \doi{10.1111/1468-0262.00151}
#' @seealso \code{\link{nmar_diagnostics}} for the strength of the instruments
#' @examples
#' # A weak instrument: age hardly predicts y
#' set.seed(1)
#' d <- data.frame(age = runif(1000, 25, 64), size = 1 + rpois(1000, 1.5))
#' d$y <- 7 + 0.005 * d$age - 0.1 * d$size + rnorm(1000, 0, 0.4)
#' d$y[runif(1000) > plogis(6.3 - 0.8 * d$y + 0.1 * d$size)] <- NA
#' fit <- nmar(y ~ age + size | size, d, method = method_calib())
#' s <- nmar_weak_ci(fit)
#' s
#' plot(s)
#' @keywords tool
#' @export
nmar_weak_ci <- function(object, level = 0.95, type = c("projection", "subset"),
                  min_ess = 30, range = NULL, assume = c("response", "shadow", "outcome")) {
  object <- .as_ps(object, "nmar_weak_ci()", .tool_engines$first)
  type <- match.arg(type)
  assume <- if (missing(assume) && identical(object$by_model, TRUE)) "outcome" else
    match.arg(assume)
  if (assume == "outcome" && !identical(object$engine, "exptilt")) {
    stop("assume = \"outcome\" is available for results of method_exptilt().", call. = FALSE)
  }
  if (assume == "shadow") {
    if (!is.null(range)) stop("`range` refers to gamma_y, which assume = ",
                              "\"shadow\" does not use.")
    s <- .shadow_set(object, level)
    est <- c(gamma_y = NA_real_, mean = s$estimate)
    out <- c(s[c("mean", "instruments", "relevance", "reset", "min_AR", "curve", "se")],
             list(assume = assume, level = level, df = s$L,
                  crit = c(gamma_y = NA_real_, mean = s$crit), estimate = est,
                  fit = if (object$converged)
                    c(mean = object$estimates[[1L]], se = object$se[[1L]]),
                  ynm = object$ynm))
    class(out) <- "nmar_weak_ci"
    return(out)
  }
  if (!is.null(range) && (!is.numeric(range) || length(range) != 2L ||
                          anyNA(range) || range[1L] >= range[2L])) {
    stop("`range` must contain a lower and a larger upper bound.")
  }
  oc <- assume == "outcome"
  st <- if (oc) .ar_setup_outcome(object) else .ar_setup(object)
  if (oc) min_ess <- 0                           # the mean does not use the weights w / p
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
  # to 20 standard deviations; with an outcome model the curve is smooth far from 0
  step <- (if (oc) 0.1 else 0.05) / st$sd_y
  steps <- step * if (oc) c(rep(1, 30L), 1.1^(1:30)) else rep(1, 400L)
  P <- .gy_walk(function(g, v) {
    p <- st$at(g, v)
    if (is.null(p) || p$ess < min_ess) NULL else p
  }, zero, steps)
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
    # beyond the limits of the search the mean continues in this direction. With the outcome
    # model the mean of nonrespondents falls with gamma_y.
    beyond <- function(i, q) st$range[i] + if (oc) c(-1, 1)[i] * sqrt(cm) * curve$se[q] else 0
    if (open[1L] && acc[j, 1L] == lim[1L]) {
      i <- if (!oc && curve$mean[1L] < curve$mean[2L]) 1L else 2L
      ext[i] <- beyond(i, 1L)
    }
    if (open[2L] && acc[j, 2L] == lim[2L]) {
      i <- if (oc || curve$mean[n] < curve$mean[n - 1L]) 1L else 2L
      ext[i] <- beyond(i, n)
    }
    set_m <- rbind(set_m, if (oc) ext else pmin(pmax(ext, st$range[1L]), st$range[2L]))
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
    est[] <- c(object$xi[[nx]], object$estimates[[1L]])
    if (!is.null(object$vcov)) {
      wald[1L, ] <- est[[1L]] + c(-z, z) * sqrt(object$vcov[nx, nx])
      wald[2L, ] <- est[[2L]] + c(-z, z) * object$se[[1L]]
    }
  }
  # the same test at the estimate, which can also use an outcome model
  fit <- if (!is.na(est[[1L]])) near(P, est[[1L]])$AR %||% NA_real_ else NA_real_
  out <- list(gamma_y = set_g, mean = set_m, assume = assume, type = type, level = level,
              df = L, crit = c(gamma_y = cg, mean = cm),
              instruments = st$instruments,
              test0 = c(AR = zero$AR, p.value = .ar_pval(zero$AR, L, st$k)),
              test_fit = c(AR = fit, p.value = .ar_pval(fit, L, st$k)),
              min_AR = min(curve$AR), limits = lim, min_ess = min_ess, range = range,
              curve = curve, estimate = est, wald = wald,
              first_stage = if (object$converged) .first_stage(object),
              ynm = object$ynm)
  class(out) <- "nmar_weak_ci"
  out
}

#' @exportS3Method
#' @noRd
print.nmar_weak_ci <- function(x, digits = 4L, ...) {
  int <- function(m) if (is.null(m)) "empty" else
    paste0("(", signif(m[, 1L], digits), ", ", signif(m[, 2L], digits), ")",
           collapse = " and ")
  cat("Identification-robust ", 100 * x$level, "% confidence sets ",
      "(Anderson-Rubin)\n\n", sep = "")
  if (identical(x$assume, "shadow")) return(.print_shadow(x, int, digits))
  oc <- identical(x$assume, "outcome")
  if (oc) cat("Outcome model and response model together\n") else
    cat("Known totals outside the response model (", x$df, "): ",
        paste(x$instruments, collapse = ", "), "\n", sep = "")
  if (!is.null(x$first_stage)) {
    if (!is.na(x$first_stage$F)) {
      cat(if (identical(x$first_stage$instruments, "E(y | x)")) "F of the outcome model" else
        "First-stage F", " = ", signif(x$first_stage$F, 3L), "\n", sep = "")
    }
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
        ")", if (!oc) paste0(",\nbeyond which fewer than ", x$min_ess,
                             " effective respondents remain"), ".\n", sep = "")
  }
  if (NROW(x$gamma_y) > 1L) {
    cat("Separate pieces: little information about gamma_y. Values that can be ",
        "ruled out\ncan be excluded with `range`.\n", sep = "")
  }
  if (is.null(x$gamma_y)) {
    cat("Empty set: ", if (oc) "the response indicators contradict the models" else
      "the known totals contradict the response model", " at every ",
        "gamma_y (smallest AR ", signif(x$min_AR, 3L), ").\n", sep = "")
  }
  if (!is.null(x$gamma_y) && isTRUE(x$test_fit[["AR"]] > x$crit[["gamma_y"]])) {
    cat("The estimate lies outside the set (AR = ", signif(x$test_fit[["AR"]], 3L), ", p = ",
        format.pval(x$test_fit[["p.value"]], 2L), ").\nAt least one assumption is probably ",
        "wrong, see ?nmar_weak_ci.\n", sep = "")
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
    cat("nmar(), with the response model: ", signif(x$fit[["mean"]], digits + 1L), "  (s.e. ",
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

#' @rdname nmar_weak_ci
#' @param x Object made by \code{nmar_weak_ci()}.
#' @param xlab,ylab,ylim Labels and limits of the axes.
#' @param col Color.
#' @param ... Further arguments of \code{\link[graphics]{plot.default}}.
#' @details
#' \strong{Plot.} \code{plot()} shows the test statistic for each value of \eqn{\gamma_y}, or
#' of the mean with \code{assume = "shadow"}, and the critical value (dashed). The set, drawn
#' as a thick line, is where the curve is below the critical value.
#' @export
plot.nmar_weak_ci <- function(x, xlab = expression(gamma[y]), ylab = "AR statistic",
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
