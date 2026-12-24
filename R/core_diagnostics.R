# Diagnostics for the response model ---------------------------------------

# First-stage F: weighted regression of y on v and the excluded instruments
# among respondents, weights w F' / F^2 (the weights of the calibration
# Jacobian; for the logit link w (1 - p) / p, which turns respondents into
# nonrespondents). Heteroskedasticity-robust, or cluster-robust with a design.
.first_stage <- function(object) {
  d <- object$d
  x <- unname(object$xi)
  eo <- .eta_obs(x, d)
  om <- d$w * d$link$ip(eo) * d$link$r1(eo)
  om <- om / mean(om)
  Z <- if (d$method == "mip") d$X else object$cal$C
  M <- cbind(d$V, Z)
  colnames(M) <- make.unique(c(colnames(d$V), colnames(Z)))
  M <- M[, setdiff(colnames(M), .aliased(M)), drop = FALSE]
  ix <- setdiff(seq_len(ncol(M)), seq_len(d$Q))
  if (!length(ix)) return(NULL)
  sc <- sqrt(colMeans(M^2))
  M <- t(t(M) / sc)
  Bi <- .solve_eq(crossprod(M * om, M), diag(ncol(M)))
  if (is.null(Bi)) return(NULL)
  b <- drop(Bi %*% crossprod(M, om * d$y))
  e <- d$y - drop(M %*% b)
  q <- M * (om * e)
  r <- length(e)
  des <- object$design
  meat <- if (is.null(des)) crossprod(q) * r / (r - ncol(M)) else
    .des_var(q, NULL, q, d$link$p(eo), d, object$nr, des)
  V <- Bi %*% meat %*% Bi
  W <- .solve_eq(V[ix, ix, drop = FALSE], b[ix])
  rss1 <- sum(om * e^2)
  e0 <- stats::lm.wfit(d$V, d$y, om)$residuals
  df2 <- if (is.null(des)) r - ncol(M) else des$df
  Fv <- if (is.null(W)) NA_real_ else sum(b[ix] * W) / length(ix)
  list(F = Fv, df1 = length(ix), df2 = df2,
       p.value = stats::pf(Fv, length(ix), df2, lower.tail = FALSE),
       partial_r = sqrt(max(0, 1 - rss1 / sum(om * e0^2))),
       instruments = colnames(M)[ix],
       coef = stats::setNames(b[ix] / sc[ix], colnames(M)[ix]))
}

# Hansen's J for all known totals: h' V^{-1} h at the Chang-Kott solution.
.j_test <- function(object) {
  d <- object$d
  K <- ncol(object$cal$C)
  df <- K - d$Q - 1L
  out <- list(J = NA_real_, df = max(df, 0L), p.value = NA_real_, gamma = NULL,
              totals = colnames(object$cal$C), note = NULL)
  if (df < 1L) {
    out$note <- "as many known totals as response parameters: nothing to test"
    return(out)
  }
  d$method <- "chang_kott"
  d$el <- FALSE
  d$Cmat <- object$cal$C
  d$Ctot <- object$cal$tot
  d$c_names <- colnames(d$Cmat)
  vf <- .ck_vmat
  if (!is.null(object$design)) {
    if (object$design$df <= K) {
      out$note <- "too few PSUs for the number of totals"
      return(out)
    }
    vf <- .ck_vmat_design(object$nr, object$design)
  }
  f <- .gamma_ck(unname(object$xi), d, object$control, vf)
  if (!f$conv) {
    out$note <- "the Chang-Kott equations did not converge"
    return(out)
  }
  h <- .h_cal(f$xi, d)
  s <- .solve_eq(vf(f$xi, d), h)
  if (is.null(s)) {
    out$note <- "singular variance matrix of the calibration totals"
    return(out)
  }
  out$J <- sum(h * s)
  out$p.value <- if (is.null(object$design)) {
    stats::pchisq(out$J, df, lower.tail = FALSE)
  } else {                                        # variance estimated on k df
    k <- object$design$df
    stats::pf(out$J * (k - df + 1) / (k * df), df, k - df + 1,
              lower.tail = FALSE)
  }
  out$gamma <- stats::setNames(f$xi[.idx_gamma(d)],
                               names(object$xi)[.idx_gamma(object$d)])
  out
}

#' Diagnostics for the response model
#'
#' Reports (i) a first-stage F statistic for the covariates excluded from the
#' response model, (ii) Hansen's J test of over-identifying restrictions using
#' all known totals, (iii) the conditioning of the calibration equations and
#' (iv) the distribution of the estimated weights. With unequal weights it also
#' shows the test of noninformative sampling described below.
#'
#' \strong{First-stage F.} \eqn{\gamma_y} is locally identified only if the
#' excluded covariates predict \eqn{y} given \eqn{v} among nonrespondents. This
#' is assessed among respondents with weights \eqn{w F'/F^2} (for the logit
#' link \eqn{w (1 - p) / p}). Small values (the usual rule of thumb is below
#' 10, borrowed from linear instrumental variables) indicate weak
#' identification; \code{\link{ps_ar}} gives confidence sets that remain valid.
#'
#' \strong{J test.} With \eqn{K} known totals and \eqn{Q + 1} response
#' parameters, \eqn{J} is asymptotically \eqn{\chi^2_{K-Q-1}} if the response
#' model is correct. It has power against covariates wrongly excluded from the
#' response model, which \code{\link{ps_gof}} does not detect, but not against
#' violations that a change in \eqn{\gamma} can absorb. A large p-value
#' therefore does not prove the exclusion restriction. With strata or clusters
#' the p-value uses the F approximation for a variance estimated on
#' (number of PSUs - number of strata) degrees of freedom.
#'
#' \strong{Noninformative sampling.} If the sampling weights are unrelated to
#' the outcome given the covariates, the weighted scores of the outcome model
#' have mean zero at the unweighted estimates. The Wald test of this condition
#' compares, in score form, weighted and unweighted estimates (Pfeffermann,
#' 1993). A small p-value calls for \code{informative = TRUE} in
#' \code{\link{ps_nmar}}; it can also indicate a misspecified outcome model.
#'
#' @param object A \code{ps_nmar} fit.
#' @return Object of class \code{"ps_diagnostics"}: lists \code{first_stage},
#'   \code{J}, \code{weights}, the scalar \code{rcond}, and, where available,
#'   \code{el_ratio} and \code{informative} (statistic, df, p-value).
#' @references
#' Pfeffermann, D. (1993). The role of sampling weights when modeling survey
#' data. \emph{International Statistical Review}, 61(2), 317-337.
#' @noRd
ps_diagnostics <- function(object) {
  .need_converged(object)
  d <- object$d
  x <- unname(object$xi)
  a <- .a_obs(x, d)
  rc <- NA_real_
  if (d$method == "calibration") {
    J <- .h_jac_gamma(x, d)
    J <- J / apply(abs(J), 1L, max)
    rc <- rcond(t(t(J) / apply(abs(J), 2L, max)))
  }
  out <- list(first_stage = .first_stage(object), J = .j_test(object),
              weights = c(min_p = min(object$p_obs), max_weight = max(a),
                          max_share = max(a) / sum(a),
                          n_eff = sum(a)^2 / sum(a^2)),
              rcond = rc, r = object$r, el_ratio = object$el_ratio,
              informative = object$informative_test)
  class(out) <- "ps_diagnostics"
  out
}

#' @exportS3Method
#' @noRd
print.ps_diagnostics <- function(x, digits = 3L, ...) {
  f <- x$first_stage
  cat("Diagnostics for the response model\n\n")
  if (!is.null(f)) {
    cat("First-stage F for the excluded covariates (",
        paste(f$instruments, collapse = ", "), "):\n  F(", f$df1, ", ", f$df2,
        ") = ", signif(f$F, digits), ", partial correlation with y ",
        signif(f$partial_r, digits), "\n", sep = "")
    if (isTRUE(f$F < 10)) cat("  Weak identification of gamma_y (F < 10): Wald ",
                               "intervals are unreliable, see ps_ar().\n", sep = "")
  }
  cat("Over-identification (", length(x$J$totals), " known totals):\n", sep = "")
  if (is.na(x$J$J)) cat("  not available:", x$J$note, "\n") else
    cat("  J = ", signif(x$J$J, digits), ", df = ", x$J$df, ", p = ",
        format.pval(x$J$p.value, digits), "\n", sep = "")
  if (isTRUE(x$el_ratio[["df"]] > 0) && !is.na(x$el_ratio[["p.value"]])) {
    cat("  Empirical likelihood ratio = ", signif(x$el_ratio[["statistic"]], digits),
        ", p = ", format.pval(x$el_ratio[["p.value"]], digits), "\n", sep = "")
  }
  if (!is.null(x$informative)) {
    cat("Noninformative sampling given the covariates: chi-squared ",
        signif(x$informative[["statistic"]], digits), ", df = ",
        x$informative[["df"]], ", p = ",
        format.pval(x$informative[["p.value"]], digits), "\n", sep = "")
  }
  if (!is.na(x$rcond)) cat("Calibration Jacobian, reciprocal condition number:",
                           signif(x$rcond, digits), "\n")
  w <- signif(x$weights, digits)
  cat("Weights w/p: smallest p ", w[["min_p"]], ", largest share of N ",
      w[["max_share"]], ", effective sample size ", round(x$weights[["n_eff"]]),
      " of ", x$r, "\n", sep = "")
  invisible(x)
}
