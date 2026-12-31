# Indices of nonignorable nonresponse --------------------------------------
#
# Proxy pattern-mixture model (Andridge and Little, 2011; Little et al., 2020). X = z'b is the
# prediction of y from the regression of respondents, X* = X sd(y) / sd(X), and response
# depends on (1 - phi) X* + phi y through an unknown function. For respondents and
# nonrespondents (X, y) is normal with different parameters, and phi identifies the mean of
# nonrespondents. Because X is a least-squares fit, sd(X) / sd(y) = r, the correlation of X
# and y among respondents, and the mean of X among respondents is that of y. With the mean
# m0 = E z'b of X in the population, eq. (10) of Little et al. becomes
#   mean(phi) = m1 - h (m1 - m0),   h = g / r,   g = (phi + (1 - phi) r) / (phi r + 1 - phi),
# so h = 1, 1 / r and 1 / r^2 for phi = 0, 0.5 and 1.
#
# For a binary outcome the same model holds for a latent normal u with y = 1 if u > 0 and
# X from a probit regression (Andridge et al., 2019). r is their two-step estimate of the
# biserial correlation. The mean and the variance of X among nonrespondents are needed.
#
# Variances: linearisation, all parameters estimated. The response probabilities are not
# modelled, so the variance is that of a sample drawn with replacement, or of the design. The
# part that a design with a finite population correction leaves out (`miss`, see
# core_design.R) is estimated with the overall response rate.

.ix_g <- function(phi, r) {
  ifelse(phi == -Inf, -1, (phi + (1 - phi) * r) / (phi * r + 1 - phi))
}
.ix_dg <- function(phi, r) {                     # derivative with respect to r
  ifelse(phi == -Inf, 0, (1 - 2 * phi) / (phi * r + 1 - phi)^2)
}

#' Indices of nonignorable nonresponse without an instrument
#'
#' Shows how far the mean of respondents can be from the population mean if response depends on the
#' outcome. No instrument is needed: the result is a range of values for a given strength
#' \code{phi} of this dependence, not one estimate. The indices are SMUB and SMAB of Little, West,
#' Boonstra and Hu (2020) and, for binary outcomes, MUBP of Andridge, West, Little, Boonstra and
#' Alvarado-Leiton (2019).
#'
#' @details
#' \strong{Model.} The covariates are combined into the proxy \eqn{X}, the prediction of the outcome
#' from a linear regression among respondents, scaled to the standard deviation of \eqn{y}. Response
#' depends on \eqn{(1 - \phi) X + \phi y} through any function. \eqn{(X, y)} is normal, with different
#' parameters for respondents and nonrespondents. The data say nothing about \eqn{\phi}:
#' \itemize{
#'   \item \eqn{\phi = 0}: response depends on the covariates only (response at random);
#'   \item \eqn{\phi = 0.5}: on both equally, the value that the authors propose for one index;
#'   \item \eqn{\phi = 1}: on the outcome only. All covariates are then instruments, the assumption of
#'     \code{nmar(y ~ x1 + x2 | 1)}.
#' }
#' Let \eqn{d} be the mean of respondents minus the mean predicted for the population, and \eqn{r}
#' the correlation of the outcome and the proxy among respondents. The bias of the respondents' mean is
#' \eqn{d}, \eqn{d / r} and \eqn{d / r^2} for \eqn{\phi} = 0, 0.5 and 1.
#'
#' \strong{Indices.} \code{bias} is this bias, \code{smub} is the bias divided by the standard
#' deviation of the outcome among respondents, and \code{smab} the part of \code{smub} that remains
#' after adjustment for the covariates, \code{smub} minus its value at \eqn{\phi = 0}.
#'
#' \strong{Binary outcomes.} With \code{family = "binomial"} the model holds for a latent normal
#' variable, and the proxy comes from a probit regression. \code{bias} is the index MUBP. It also needs
#' the variance of the proxy among nonrespondents. If only population totals are known, it is taken to be
#' that of respondents.
#'
#' \strong{Limits.}
#' \itemize{
#'   \item The covariates must predict the outcome. In the application of the authors the range contained
#'     the true bias for most variables with \eqn{r > 0.4} (0.3 for binary ones) and for few others.
#'   \item The range \eqn{0 \le \phi \le 1} leaves out response that depends on the proxy and on the
#'     outcome in opposite directions. \code{phi = -Inf}, response depends on their difference, is the
#'     extreme case of this.
#'   \item The index is close to zero if respondents and the population have the same covariate
#'     means, also if response depends on the outcome. Covariates used for calibration or
#'     post-stratification of the weights therefore do not help.
#'   \item A covariate that affects response beyond the proxy and the outcome is not in the model. If there
#'     is an instrument, use \code{\link{nmar}} and \code{\link{nmar_sensitivity}}, which allow for
#'     such covariates.
#'   \item With many covariates and few respondents \eqn{r} is too large and the range too narrow.
#' }
#'
#' \strong{Standard errors} are analytic and include the estimation of the regression. They treat
#' \code{phi} as known. The papers use Bayesian intervals and no survey weights; the weights and
#' these standard errors are additions of this package. \code{range} is the union of the intervals over
#' the values of \code{phi}.
#'
#' @param formula \code{y ~ x1 + x2}. The outcome is \code{NA} for nonrespondents.
#' @param data Data frame, or design of the \code{survey} package.
#' @param phi Values of \eqn{\phi}, at most 1.
#' @param family \code{"gaussian"} or \code{"binomial"}. Default: \code{"binomial"} if the outcome is
#'   0/1 or logical.
#' @param totals Population totals of the covariates, as in \code{\link{method_calib}}, if they are not
#'   to be estimated from the sample. The data can then consist of respondents only.
#' @param level Level of the confidence intervals.
#' @param weights,counts As in \code{\link{nmar}}.
#' @return Object of class \code{"nmar_index"}, a list with \code{table} (one row for each \code{phi}:
#'   mean, bias, \code{smub} and \code{smab} with standard errors, and the interval of the mean),
#'   \code{r} (correlation of the outcome and the proxy), \code{respondents} (their mean) and
#'   \code{range}.
#' @references
#' Andridge, R. R., and Little, R. J. A. (2011). Proxy pattern-mixture analysis for survey
#' nonresponse. Journal of Official Statistics, 27(2), 153--180.
#'
#' Andridge, R. R., West, B. T., Little, R. J. A., Boonstra, P. S., and Alvarado-Leiton, F. (2019).
#' Indices of non-ignorable selection bias for proportions estimated from non-probability samples.
#' Journal of the Royal Statistical Society Series C, 68(5), 1465--1483. \doi{10.1111/rssc.12371}
#'
#' Little, R. J. A., West, B. T., Boonstra, P. S., and Hu, J. (2020). Measures of the degree of
#' departure from ignorable sample selection. Journal of Survey Statistics and Methodology, 8(5),
#' 932--964. \doi{10.1093/jssam/smz023}
#' @seealso \code{\link{nmar_sensitivity}} for results of \code{nmar()} with an instrument;
#'   \code{\link{method_exptilt}}, section on models without an instrument
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(1000), x2 = rnorm(1000))
#' y <- 1 + d$x1 + 0.5 * d$x2 + rnorm(1000)
#' d$y <- ifelse(runif(1000) < plogis(1.5 - 0.5 * y), y, NA)
#' mean(y)
#' nmar_index(y ~ x1 + x2, d)
#'
#' # share of y > 1
#' d$high <- as.numeric(d$y > 1)
#' nmar_index(high ~ x1 + x2, d)
#' @keywords tool
#' @export
nmar_index <- function(formula, data, phi = c(0, 0.5, 1), family = NULL, totals = NULL,
                       level = 0.95, weights = NULL, counts = NULL) {
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    stop("`formula` must be a formula with the outcome on the left side, for example y ~ x1 + x2.",
         call. = FALSE)
  }
  if (any(c("|", ".", "offset") %in% all.names(formula))) {
    stop("Write the formula as y ~ x1 + x2, without `|`, `.` and offsets: all covariates predict ",
         "the outcome, and none is an instrument.", call. = FALSE)
  }
  if (!is.numeric(phi) || !length(phi) || anyNA(phi) || any(phi > 1)) {
    stop("`phi` must be numbers not larger than 1.", call. = FALSE)
  }
  if (!is.numeric(level) || length(level) != 1L || !isTRUE(level > 0 && level < 1)) {
    stop("`level` must be a number between 0 and 1.", call. = FALSE)
  }
  vars <- if (.is_design(data)) data$variables else data
  .check_vars(formula, names(vars))
  k <- eval(substitute(counts), vars, parent.frame())
  w <- eval(substitute(weights), vars, parent.frame())
  if (!is.null(k)) {
    i <- .count_rows(data, k)
    if (is.numeric(w) && length(w) == nrow(data)) w <- w[i]
    data <- data[i, , drop = FALSE]
    rownames(data) <- NULL
  }
  if (!is.null(w)) data <- nmar_weighted_design(data, w)

  y <- eval(formula[[2L]], if (.is_design(data)) data$variables else data, environment(formula))
  if (is.logical(y)) y <- as.numeric(y)
  if (!is.numeric(y)) stop("The outcome must be numeric, 0/1 or logical.", call. = FALSE)
  bin <- all(y[!is.na(y)] %in% c(0, 1))
  family <- if (is.null(family)) c("gaussian", "binomial")[1L + bin] else
    match.arg(family, c("gaussian", "binomial"))
  if (family == "binomial" && !bin) {
    stop("family = \"binomial\" needs a 0/1 outcome.", call. = FALSE)
  }
  f <- function(e, lhs = NULL) {
    o <- stats::as.formula(call("~", e))
    if (!is.null(lhs)) o <- stats::as.formula(call("~", lhs, e))
    environment(o) <- environment(formula)
    o
  }
  if (length(attr(stats::terms(f(formula[[3L]])), "term.labels")) < 1L) {
    stop("`formula` needs at least one covariate.", call. = FALSE)
  }
  M <- stats::model.frame(f(formula[[3L]]), if (.is_design(data)) data$variables else data,
                          na.action = stats::na.pass)[!is.na(y), , drop = FALSE]
  if (all(vapply(M, function(v) nrow(unique(as.matrix(v))) < 2L, TRUE))) {
    stop("The covariates are constant among respondents.", call. = FALSE)
  }
  x <- .fit_input(f(formula[[2L]], call("!", call("is.na", formula[[2L]]))), data,
                  f(formula[[3L]]), NULL, totals, NULL, "logit", stats::gaussian(), NULL)
  y <- as.numeric(x$U[, 2L])
  if (length(y) <= ncol(x$C) + 1L) stop("Too few respondents for the model.", call. = FALSE)
  if (stats::sd(y) == 0) stop("The outcome is constant among respondents.", call. = FALSE)
  o <- if (family == "gaussian") .ix_normal(x, y, phi) else .ix_probit(x, y, phi)

  # ---- variances: L, linearised values of all rows; D, those that respondents would have ----
  v <- function(m) {
    V <- .ix_var(o$L[[m]], if (!is.null(x$des$miss)) o$D[[m]], x)
    if (!is.null(x$TV)) {
      G <- o$G[[m]][, colnames(x$TV), drop = FALSE]
      V <- V + rowSums((G %*% x$TV) * G)
    }
    sqrt(pmax(V, 0))
  }
  df <- .des_df(x$des)
  q <- stats::qt((1 + level) / 2, df)
  tab <- data.frame(phi = phi, mean = o$mean, se = v("mean"))
  tab$lower <- tab$mean - q * tab$se
  tab$upper <- tab$mean + q * tab$se
  tab$bias <- o$m1 - o$mean
  tab$se_bias <- v("bias")
  if (family == "gaussian") {
    tab$smub <- o$smub
    tab$se_smub <- v("smub")
    tab$smab <- o$smab
    tab$se_smab <- v("smab")
  }
  structure(list(call = match.call(), y_name = .dp(formula[[2L]]), family = family, table = tab,
                 r = o$r, respondents = o$m1, sd = o$sd, level = level,
                 range = c(lower = min(tab$lower), upper = max(tab$upper)),
                 n = x$n, n_respondents = sum(x$R), n_covariates = ncol(x$C) - 1L,
                 response_rate = sum(x$w[x$R]) / x$N,
                 variance_from_respondents = isTRUE(o$tied)), class = "nmar_index")
}

# Variances of the totals of the columns of L (already weighted).
.ix_var <- function(L, D, x) {
  if (is.null(x$des)) {
    n <- nrow(L)
    return(colSums(sweep(L, 2L, colMeans(L))^2) * n / (n - 1))
  }
  V <- diag(as.matrix(x$des$var(L)))
  if (!is.null(D)) {
    f <- min(sum(x$w[x$R]) / x$N, 1)
    V <- V + (1 - f) * colSums(x$des$miss[x$R] * D^2)
  }
  V
}

# Covariates in the population: means `t` of the columns of C, the matrix `Z` of all units
# with the columns whose totals come from the sample (zero elsewhere), and `own_N`.
.ix_pop <- function(x) {
  Z <- x$C
  Z[, !colnames(Z) %in% x$own] <- 0
  list(t = x$tot / x$N, Z = Z, w = x$w, own_N = "(Intercept)" %in% x$own)
}

# Each linearised value belongs to one unit: psi = R a + b, b the part of the population.
.ix_normal <- function(x, y, phi) {
  R <- x$R
  C <- x$C[R, , drop = FALSE]
  p <- .ix_pop(x)
  w <- x$w[R]
  W <- sum(w)
  f <- stats::lm.wfit(C, y, w)
  b <- f$coefficients
  e <- f$residuals
  m1 <- sum(w * y) / W
  s2 <- sum(w * (y - m1)^2) / W
  se2 <- sum(w * e^2) / W
  if (1 - se2 / s2 < 1e-8) {
    stop("The covariates do not predict the outcome among respondents.", call. = FALSE)
  }
  r <- sqrt(1 - se2 / s2)
  m0 <- sum(p$t * b)
  d <- m1 - m0
  h <- .ix_g(phi, r) / r
  dh <- (.ix_dg(phi, r) - h) / r
  # influence values of respondents, times w / W
  i1 <- (y - m1) / W
  is2 <- ((y - m1)^2 - s2) / W
  ie2 <- (e^2 - se2) / W
  ir <- (se2 / s2^2 * is2 - ie2 / s2) / (2 * r)
  i0 <- drop(C %*% .solve_eq(crossprod(C * sqrt(w)), p$t)) * e
  b0 <- p$w * (drop(p$Z %*% b) - if (p$own_N) m0 else 0) / x$N
  k <- length(phi)
  L <- function(a, c0) {                         # a: respondents; c0: factor of m0
    M <- tcrossprod(b0, c0)
    M[R, ] <- M[R, ] + a * w
    M
  }
  a_mean <- outer(i1, 1 - h) + outer(i0, h) - outer(ir, dh * d)
  a_bias <- outer(i1, h) - outer(i0, h) + outer(ir, dh * d)
  sm <- function(c1, dc) {                       # c1 d / sd(y), c1 = h or h - h(phi = 0) = h - 1
    (outer(i1 - i0, c1) + outer(ir, dc * d) - outer(is2, c1 * d / (2 * s2))) / sqrt(s2)
  }
  G0 <- (b - c(m0, rep(0, length(b) - 1L))) / x$N   # derivative of m0 with respect to the totals
  G <- function(c0) matrix(outer(c0, G0), k, dimnames = list(NULL, names(b)))
  s <- sqrt(s2)
  a <- list(mean = a_mean, bias = a_bias, smub = sm(h, dh), smab = sm(h - 1, dh))
  c0 <- list(mean = h, bias = -h, smub = -h / s, smab = -(h - 1) / s)
  list(mean = m1 - h * d, m1 = m1, sd = s, r = r, smub = h * d / s, smab = (h - 1) * d / s,
       L = Map(L, a, c0), D = lapply(a, function(v) v * w), G = lapply(c0, G))
}

# Estimating equations for theta = (b, mx, log vx, u1, atanh r, mx0, log vx0, f):
#   b   probit regression of respondents;    mx, vx  moments of X among respondents;
#   u1  Phi(u1) = mean of y;                 r   likelihood of y given X, two-step;
#   mx0, vx0  moments of X among nonrespondents;   f   share of respondents.
.ix_probit <- function(x, y, phi) {
  R <- x$R
  C <- x$C[R, , drop = FALSE]
  p <- .ix_pop(x)
  w <- x$w[R]
  W <- sum(w)
  P <- ncol(C)
  fit <- .resp_family(stats::binomial("probit"), 5L)$fit(C, y, w)
  if (!fit$conv) {
    stop("The probit regression of the outcome has no solution", if (isTRUE(fit$separation))
      ": the covariates separate the respondents with 0 and 1", ".", call. = FALSE)
  }
  b <- fit$phi[seq_len(P)]
  micro <- all(colnames(C) %in% x$own)
  C0 <- if (micro) x$C[!R, , drop = FALSE]
  w0 <- if (micro) x$w[!R]
  f <- W / x$N
  if (f >= 1) stop("The respondents' weights sum to at least the population size.", call. = FALSE)
  X <- drop(C %*% b)
  mx <- sum(w * X) / W
  vx <- sum(w * (X - mx)^2) / W
  if (vx < 1e-8) stop("The covariates do not predict the outcome among respondents.", call. = FALSE)
  u1 <- stats::qnorm(sum(w * y) / W)
  s <- 2 * y - 1
  ll <- function(r, z, u) sum(w * stats::pnorm(s * (u + r * z) / sqrt(1 - r^2), log.p = TRUE))
  r <- stats::optimize(ll, c(-0.999, 0.999), z = (X - mx) / sqrt(vx), u = u1, maximum = TRUE,
                       tol = 1e-10)$maximum
  mx0 <- (sum(p$t * b) - f * mx) / (1 - f)
  vx0 <- if (micro) sum(w0 * (drop(C0 %*% b) - mx0)^2) / sum(w0) else vx
  if (vx0 <= 0) stop("The covariates do not vary among nonrespondents.", call. = FALSE)
  th <- c(b, mx, log(vx), u1, atanh(r), mx0, log(vx0), f)
  id <- as.list(P + 1:7)
  names(id) <- c("mx", "vx", "u1", "r", "mx0", "vx0", "f")
  # rows: units; a: respondents' part, c: part of the population
  psi <- function(th) {
    b <- th[seq_len(P)]
    g <- function(k) th[id[[k]]]
    X <- drop(C %*% b)
    vx <- exp(g("vx"))
    r <- tanh(g("r"))
    z <- (X - g("mx")) / sqrt(vx)
    mills <- function(e) s * exp(stats::dnorm(e, log = TRUE) - stats::pnorm(s * e, log.p = TRUE))
    q <- (g("u1") + r * z) / sqrt(1 - r^2)
    list(a = w * cbind(C * mills(X), X - g("mx"), (X - g("mx"))^2 / vx - 1,
                       y - stats::pnorm(g("u1")), mills(q) * (z + r * g("u1")) / sqrt(1 - r^2),
                       -(X - g("mx0")), if (micro) 0 else (X - g("mx"))^2 / vx - exp(g("vx0") - g("vx")),
                       1),
         c = p$w * cbind(drop(p$Z %*% b) - if (p$own_N) g("mx0") else 0,
                         if (micro) (!R) * ((drop(x$C %*% b) - g("mx0"))^2 / exp(g("vx0")) - 1) else 0,
                         if (p$own_N) -g("f") else 0))
  }
  known <- ifelse(names(x$tot) %in% x$own, 0, x$tot)
  tot <- function(th) {
    q <- psi(th)
    v <- colSums(q$a)
    j <- P + 5:7
    v[j] <- v[j] + colSums(q$c) + c(sum(known * th[seq_len(P)]) - known[1L] * th[id$mx0], 0,
                                    -known[1L] * th[id$f])
    v / x$N
  }
  est <- function(th) {
    r <- tanh(th[id$r])
    f <- th[id$f]
    vx <- exp(th[id$vx])
    g <- .ix_g(phi, r)
    v0 <- pmax(1 + g^2 * (exp(th[id$vx0]) / vx - 1), .Machine$double.eps)
    f * stats::pnorm(th[id$u1]) +
      (1 - f) * stats::pnorm((th[id$u1] + g * (th[id$mx0] - th[id$mx]) / sqrt(vx)) / sqrt(v0))
  }
  J <- .num_jac(tot, th)
  H <- matrix(.num_jac(est, th), length(phi))    # derivatives of the means
  H1 <- matrix(0, length(phi), length(th))
  H1[, id$u1] <- stats::dnorm(u1)
  q <- psi(th)
  A <- tryCatch(solve(J), error = function(e) stop("The standard errors cannot be computed: ",
                                                   "singular equations.", call. = FALSE))
  K <- list(mean = -H %*% A / x$N, bias = -(H1 - H) %*% A / x$N)
  j <- P + 5:7
  all_rows <- matrix(0, x$n, length(th))
  all_rows[, j] <- q$c
  all_rows[R, ] <- all_rows[R, ] + q$a
  other <- matrix(0, nrow(C), length(th))        # respondents, had they not responded
  other[, j] <- q$c[R, ]
  if (micro) other[, id$vx0] <- w * ((X - mx0)^2 / vx0 - 1)
  D <- all_rows[R, , drop = FALSE] - other
  Gt <- matrix(0, length(th), P, dimnames = list(NULL, names(x$tot)))
  Gt[id$mx0, ] <- b                              # derivatives with respect to the totals
  Gt[id$mx0, 1L] <- b[1L] - mx0
  Gt[id$f, 1L] <- -f
  list(mean = est(th), m1 = stats::pnorm(u1), r = r, tied = !micro,
       L = lapply(K, function(k) tcrossprod(all_rows, k)),
       D = lapply(K, function(k) tcrossprod(D, k)), G = lapply(K, function(k) k %*% Gt))
}

#' @exportS3Method
#' @noRd
print.nmar_index <- function(x, digits = 4L, ...) {
  t <- x$table
  cat("Indices of nonignorable nonresponse, ",
      if (x$family == "gaussian") "normal" else "probit", " proxy pattern-mixture model\n\n", sep = "")
  cat("Outcome: ", x$y_name, "\n", sep = "")
  cat("Respondents: ", x$n_respondents, if (x$n > x$n_respondents) paste(" of", x$n),
      ", their mean ", format(round(x$respondents, digits)), "\n", sep = "")
  cat("Correlation of the outcome and its proxy: ", format(round(x$r, 2L)), "\n\n", sep = "")
  o <- data.frame(phi = t$phi, mean = t$mean, lower = t$lower, upper = t$upper, bias = t$bias)
  if (x$family == "gaussian") o <- cbind(o, SMUB = t$smub, SMAB = t$smab) else names(o)[5L] <- "MUBP"
  print(format(round(o, digits)), row.names = FALSE)
  cat("\nphi: response depends on the covariates only (0), equally on both (0.5), on the outcome ",
      "only (1)\n", sep = "")
  if (nrow(t) > 1L) {
    cat("Union of the ", 100 * x$level, "% intervals: ", format(round(x$range[[1L]], digits)), " to ",
        format(round(x$range[[2L]], digits)), "\n", sep = "")
  }
  if (x$variance_from_respondents) {
    cat("The proxy is assumed to have the same variance among nonrespondents as among respondents.\n")
  }
  lim <- if (x$family == "gaussian") 0.4 else 0.3
  if (x$r < lim) {
    cat("The covariates predict the outcome weakly (correlation below ", lim, "): the indices are ",
        "not reliable.\n", sep = "")
  }
  invisible(x)
}
