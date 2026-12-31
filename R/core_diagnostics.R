# Diagnostics for the response model ---------------------------------------

# First-stage F: weighted regression of y on v and the excluded instruments
# among respondents, weights w F' / F^2 (the weights of the calibration
# Jacobian; for the logit link w (1 - p) / p, which turns respondents into
# nonrespondents). Heteroskedasticity-robust, or cluster-robust with a design.
# For identification = "model" of method_exptilt() the regressor is E_0(y | z): its part that
# is not linear in v identifies gamma_y, since d log{(1 - pi) / pi} / d gamma_y = -E_0(y | z).
.first_stage <- function(object) {
  d <- object$d
  x <- unname(object$xi)
  eo <- .eta_obs(x, d)
  om <- d$w * d$link$ip(eo) * d$link$r1(eo)
  om <- om / mean(om)
  Z <- if (isTRUE(object$by_model)) {
    cbind("E(y | x)" = .mom_Rc(x, d, d$X, d$V)$m0)
  } else if (d$method == "mip") d$X else object$cal$C
  M <- cbind(d$V, Z)
  colnames(M) <- make.unique(c(colnames(d$V), colnames(Z)))
  M <- M[, setdiff(colnames(M), .aliased(M)), drop = FALSE]
  ix <- setdiff(seq_len(ncol(M)), seq_len(d$Q))
  if (!length(ix)) return(NULL)
  sc <- sqrt(colMeans(M^2))
  M <- t(t(M) / sc)
  Bi <- .solve_eq(crossprod(M * om, M), diag(ncol(M)))
  if (is.null(Bi)) return(NULL)
  # Without a total of every response-model covariate the instruments must also identify
  # the coefficients of these covariates: F for the outcome alone says nothing.
  no_total <- d$method != "mip" && !is.null(object$engine) && {
    r <- stats::lm.fit(Z, d$V)$residuals
    max(abs(r)) > 1e-7 * max(abs(d$V))
  }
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
  Fv <- if (is.null(W) || no_total) NA_real_ else sum(b[ix] * W) / length(ix)
  list(F = Fv, df1 = length(ix), df2 = df2,
       p.value = stats::pf(Fv, length(ix), df2, lower.tail = FALSE),
       partial_r = sqrt(max(0, 1 - rss1 / sum(om * e0^2))),
       instruments = colnames(M)[ix],
       note = if (no_total) "a covariate of the response model is without a total",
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

#' Checks of an NMAR result: instruments, extra totals and weights
#'
#' Shows how well the data identify the effect of the outcome on response, whether extra
#' totals agree with the response model, and how unequal the weights are.
#'
#' @details
#' \strong{Strength of the instruments.} The effect of the outcome on response is
#' identified only if the instruments (covariates that are not in the response model)
#' predict \code{y} given the covariates of the response model. The F statistic measures
#' this among respondents, with weights \eqn{w F'/F^2}, \eqn{F} the response probability (for
#' the logit link \eqn{w (1 - p) / p}). With F below 10, a rule of thumb for linear
#' instrumental variables, the usual confidence intervals are unreliable. Use
#' \code{\link{nmar_weak_ci}} then. The same holds if the instrument is a nonlinear term, such
#' as \code{x1:x2}: in simulations in which it was not related to \code{y}, F was below 10 in
#' 175 of 176 samples. With several covariates in the response model that have no
#' total, as \code{\link{method_el}} allows, F for the outcome alone has no meaning and is
#' \code{NA}. For \code{method_exptilt(identification = "model")} F measures the part of the
#' expected outcome that is not linear in the covariates of the response model. It should be
#' above 30, see \code{\link{method_exptilt}}.
#'
#' \strong{Extra totals.} With more totals than response parameters, the J test checks
#' whether one response model can reproduce all of them. A small p-value speaks against the
#' response model, for example because an instrument affects response directly. A large one
#' does not prove the model: the test cannot detect errors that other values of the
#' coefficients make up for. With a survey design the p-value uses the F distribution.
#' \code{\link{method_exptilt}} uses no totals, so there is no such test.
#'
#' \strong{Sampling weights.} If the weights are unequal and the outcome model is fitted
#' without them, a test shows whether the weights are related to the outcome given the
#' covariates (Pfeffermann, 1993). A small p-value calls for \code{informative = TRUE} in
#' \code{\link{method_exptilt}} or \code{\link{method_selection}}, or shows a wrong outcome
#' model.
#'
#' @param object Result of \code{\link{nmar}} with \code{\link{method_calib}},
#'   \code{\link{method_el}}, \code{\link{method_exptilt}} or \code{\link{method_selection}}
#'   (not \code{"heckman"}).
#' @return Object of class \code{"nmar_diagnostics"}: lists \code{first_stage} and \code{J},
#'   \code{weights} (smallest response probability, largest weight and its share, effective
#'   sample size), \code{rcond} (condition of the equations of
#'   \code{method_selection()}) and, where available, \code{el_ratio} and
#'   \code{informative} (statistic, degrees of freedom, p-value).
#' @references
#' Pfeffermann, D. (1993). The role of sampling weights when modeling survey data.
#' International Statistical Review, 61(2), 317--337. \doi{10.2307/1403631}
#' @seealso \code{\link{nmar_weak_ci}}, \code{\link{nmar_sensitivity}}
#' @examples
#' set.seed(1)
#' d <- data.frame(age = runif(1000, 25, 64), size = 1 + rpois(1000, 1.5))
#' d$y <- 7 + 0.03 * d$age - 0.1 * d$size + rnorm(1000, 0, 0.4)
#' d$y[runif(1000) > plogis(6.3 - 0.8 * d$y + 0.1 * d$size)] <- NA
#' fit <- nmar(y ~ age + size | size, d, method = method_calib())
#' nmar_diagnostics(fit)
#' @keywords tool
#' @export
nmar_diagnostics <- function(object) {
  object <- .as_ps(object, "nmar_diagnostics()", .tool_engines$first)
  .need_converged(object)
  d <- object$d
  x <- unname(object$xi)
  a <- .a_obs(x, d) * (if (is.null(object$engine)) 1 else object$cal_factor %||% 1)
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
              informative = object$informative_test,
              calibrated = d$method != "mip")
  class(out) <- "nmar_diagnostics"
  out
}

#' @exportS3Method
#' @noRd
print.nmar_diagnostics <- function(x, digits = 3L, ...) {
  f <- x$first_stage
  cat("Diagnostics for the response model\n\n")
  if (!is.null(f)) {
    none <- identical(f$instruments, "E(y | x)")
    cat(if (none) paste0("F for the part of E(y | x) that is not linear in the covariates\n",
                         "of the response model") else
      paste0("First-stage F for the excluded covariates (",
             paste(f$instruments, collapse = ", "), ")"), ":\n  F(", f$df1, ", ", f$df2,
        ") = ", signif(f$F, digits), ", partial correlation with y ",
        signif(f$partial_r, digits), "\n", sep = "")
    if (!is.null(f$note)) cat("  no F: ", f$note, "\n", sep = "")
    lo <- if (none) .curvature_min else 10
    if (isTRUE(f$F < lo)) cat("  Weak identification of gamma_y (F < ", lo, "): Wald ",
                              "intervals are unreliable, see nmar_weak_ci().\n", sep = "")
  }
  if (x$calibrated) {
    cat("Over-identification (", length(x$J$totals), " totals):\n", sep = "")
    if (is.na(x$J$J)) cat("  not available:", x$J$note, "\n") else cat("  J = ", signif(x$J$J, digits), ", df = ", x$J$df, ", p = ",
        format.pval(x$J$p.value, digits), "\n", sep = "")
  }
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
  cat("Weights w/p: smallest p ", w[["min_p"]], ", largest share of the total ",
      w[["max_share"]], ", effective sample size ", round(x$weights[["n_eff"]]),
      " of ", x$r, "\n", sep = "")
  invisible(x)
}
