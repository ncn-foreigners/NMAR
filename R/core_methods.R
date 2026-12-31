# S3 methods ---------------------------------------------------------------
#' @importFrom stats coef confint getCall nobs predict residuals setNames vcov weights
NULL


# Population size, with the sum of the weights if it differs
.show_N <- function(x) {
  paste0(format(x$N), if (abs(x$N_hat / x$N - 1) > 1e-8)
    paste0(" (sum of weights ", format(x$N_hat), ")"))
}

.describe <- function(x) {
  if (x$model == "sample") {
    if (x$family$family == "gaussian" && x$family$link == "identity") {
      "Gaussian model before nonresponse"
    } else paste0(x$family$family, "(", x$family$link, ") model before nonresponse")
  } else paste0(x$family$family, "(", x$family$link, ") model among respondents")
}

#' @exportS3Method
#' @noRd
print.ps_nmar <- function(x, ...) {
  cat("Estimation under NMAR nonresponse\n")
  cat("Outcome: ", .describe(x), "; response: ", x$link, "; method: ", x$method,
      "\n", sep = "")
  cat("n =", x$n, " respondents r =", x$r, " N =", .show_N(x), "\n")
  if (x$n == x$r) cat("No rows for nonrespondents; their share is taken from N.\n")
  if (!x$converged) {
    cat("The solver did NOT converge; no estimates are available.\n")
    return(invisible(x))
  }
  cat("\nEstimated population mean of the target variable:\n")
  tab <- rbind(Estimate = x$estimates, `Std. Error` = c(x$se[1:3], NA))
  print(signif(tab, 6L))
  invisible(x)
}

#' @exportS3Method
#' @noRd
summary.ps_nmar <- function(object, level = 0.95, ...) {
  se <- if (is.null(object$vcov)) rep(NA_real_, length(object$xi)) else
    sqrt(pmax(diag(object$vcov), 0))
  df <- .des_df(object$design)
  tab <- cbind(Estimate = object$xi, `Std. Error` = se,
               `z value` = object$xi / se,
               `Pr(>|z|)` = 2 * stats::pt(-abs(object$xi / se), df))
  if (is.finite(df)) colnames(tab)[3:4] <- c("t value", "Pr(>|t|)")
  z <- stats::qt((1 + level) / 2, .des_df(object$design))
  est <- object$estimates
  sm <- c(object$se[1:3], NA)
  means <- cbind(Estimate = est, `Std. Error` = sm, lower = est - z * sm,
                 upper = est + z * sm)
  ig <- .idx_gamma(object$d)
  out <- list(call = object$call, fit = object[c("method", "model", "link",
    "converged", "n", "r", "N", "N_hat", "family", "design", "aliased", "imputation", "M",
    "sampling", "delta", "informative", "informative_test", "el_ratio",
    "totals_from")],
    outcome = tab[seq_len(object$d$P), , drop = FALSE],
    dispersion = if (object$d$D) tab[object$d$P + seq_len(object$d$D), , drop = FALSE],
    response = tab[ig, , drop = FALSE], means = means, level = level,
    lin = object$se[4:5])
  class(out) <- "summary.ps_nmar"
  out
}

#' @exportS3Method
#' @noRd
print.summary.ps_nmar <- function(x, digits = 4L, ...) {
  f <- x$fit
  cat("Call:\n")
  print(x$call)
  cat("\nOutcome: ", .describe(f), "; response: ", f$link, "; method: ", f$method,
      "\nn = ", f$n, ", r = ", f$r, ", N = ", .show_N(f), "\n", sep = "")
  if (f$n == f$r) cat("No rows for nonrespondents; their share is taken from N.\n")
  if (!f$converged) {
    cat("The solver did NOT converge; no estimates are available.\n")
    return(invisible(x))
  }
  cat("\nOutcome model:\n")
  print(signif(rbind(x$outcome, x$dispersion), digits))
  cat("\nResponse model:\n")
  print(signif(x$response, digits))
  if (isTRUE(f$el_ratio[["df"]] > 0)) {
    cat("Empirical likelihood ratio for the ", f$el_ratio[["df"]],
        " over-identifying totals: ", signif(f$el_ratio[["statistic"]], digits),
        if (!is.na(f$el_ratio[["p.value"]]))
          paste0(", p = ", format.pval(f$el_ratio[["p.value"]], 3)), "\n", sep = "")
  }
  if (!is.null(f$delta)) {
    cat("Fixed direct effects (not estimated): ",
        paste0(names(f$delta), " = ", signif(f$delta, digits), collapse = ", "),
        "\n", sep = "")
  }
  cat("\nPopulation mean of the target variable (", 100 * x$level,
      "% intervals):\n", sep = "")
  print(signif(x$means, digits + 2L))
  des <- f$design
  cat("\nStandard errors: sandwich, ",
      if (is.null(des)) switch(f$sampling, fixed = "fixed-size sampling design",
                               poisson = "Poisson sampling design",
                               wr = "sampling fraction ignored") else
        paste0(des$label, ", ", des$df, " df"), ".\n", sep = "")
  src <- table(factor(f$totals_from, c("known", "sample", "external")))
  if (any(src[-1L] > 0)) {
    cat("Totals: ", paste0(src[src > 0], " ", c("known", "from the sample",
      "from another survey")[src > 0], collapse = ", "), ".\n", sep = "")
  }
  if (isTRUE(f$informative)) {
    cat("Informative sampling: models fitted with the sampling weights.\n")
  } else if (!is.null(f$informative_test)) {
    cat("Test of noninformative sampling given the covariates: p = ",
        format.pval(f$informative_test[["p.value"]], 3), "\n", sep = "")
  }
  if (!is.na(x$lin[1L])) {
    cat("For comparison, eq. (29) of Pfeffermann and Sikov for Y1, which\n",
        "understates the variance: ", signif(x$lin[1L], digits),
        " (randomisation)", if (!is.na(x$lin[2L]))
          paste0(", ", signif(x$lin[2L], digits), " (model)"), ".\n", sep = "")
  }
  cat("See nmar_diagnostics() for identification and the J test.\n")
  invisible(x)
}

#' @exportS3Method
#' @noRd
coef.ps_nmar <- function(object, ...) object$xi

#' @exportS3Method
#' @noRd
vcov.ps_nmar <- function(object, ...) {
  if (is.null(object$vcov)) {
    p <- length(object$xi)
    return(matrix(NA_real_, p, p, dimnames = list(names(object$xi),
                                                  names(object$xi))))
  }
  object$vcov
}

#' @exportS3Method
#' @noRd
nobs.ps_nmar <- function(object, ...) object$r

#' Confidence intervals
#'
#' Wald intervals for the model parameters or the estimated means, with \eqn{t}
#' quantiles if the fit has a survey design.
#' @param object A \code{ps_nmar} fit.
#' @param parm Parameter names or numbers, or \code{"means"} for the estimates
#'   \code{Y1}, \code{Y2}, \code{Y3}. Default: all model parameters.
#' @param level Confidence level.
#' @param ... Unused.
#' @return A matrix with lower and upper limits.
#' @exportS3Method
#' @noRd
confint.ps_nmar <- function(object, parm, level = 0.95, ...) {
  if (!missing(parm) && identical(parm, "means")) {
    b <- object$estimates[c("Y1", "Y2", "Y3")]
    s <- object$se[1:3]
  } else {
    b <- object$xi
    s <- sqrt(pmax(diag(stats::vcov(object)), 0))
    if (!missing(parm)) {
      if (is.character(parm) && !all(parm %in% names(b))) {
        stop("Unknown parameter: ", paste(setdiff(parm, names(b)), collapse = ", "))
      }
      b <- b[parm]
      s <- s[parm]
    }
  }
  a <- c((1 - level) / 2, (1 + level) / 2)
  df <- .des_df(object$design)
  out <- cbind(b + stats::qt(a[1L], df) * s, b + stats::qt(a[2L], df) * s)
  dimnames(out) <- list(names(b), paste(format(100 * a, trim = TRUE, digits = 3), "%"))
  out
}

#' Weights for the respondents
#'
#' @param object A \code{ps_nmar} fit.
#' @param type \code{"final"}: \eqn{w_i / \hat p_i}, which reproduce the
#'   calibration totals (all known totals for \code{method = "el"}, where the
#'   weights include the calibration factors); \code{"sampling"}: \eqn{w_i};
#'   \code{"response"}: \eqn{1 / \hat p_i}.
#' @param full If TRUE, a vector for all rows of \code{data}, with 0 for
#'   nonrespondents.
#' @param ... Unused.
#' @return Numeric vector named by the rows of \code{data}. Standard errors
#'   computed elsewhere from the final weights treat them as fixed.
#' @exportS3Method
#' @noRd
weights.ps_nmar <- function(object, type = c("final", "sampling", "response"),
                            full = FALSE, ...) {
  type <- match.arg(type)
  d <- object$d
  if (type != "sampling") .need_converged(object)
  kf <- if (is.null(object$cal_factor)) 1 else object$cal_factor
  w <- switch(type, final = d$w / object$p_obs * kf, sampling = d$w,
              response = 1 / object$p_obs)
  if (full) {
    out <- numeric(object$n)
    out[d$rows] <- w
    return(stats::setNames(out, seq_len(object$n)))
  }
  stats::setNames(w, d$rows)
}

#' Predictions
#'
#' @param object A \code{ps_nmar} fit.
#' @param newdata Data frame with the covariates of both models; default: the
#'   estimation sample.
#' @param type \code{"nonrespondents"}, \code{"respondents"},
#'   \code{"population"}: conditional mean of the target variable given the
#'   covariates in the respective group; \code{"response"}: response
#'   probability given the covariates, \eqn{\Pr(R = 1 \mid z)}.
#' @param scale \code{"target"} applies the target transformation inside the
#'   expectation, \code{"model"} uses the modelled outcome.
#' @param ... Unused.
#' @return Numeric vector; \code{NA} for rows with missing covariates.
#' @exportS3Method
#' @noRd
predict.ps_nmar <- function(object, newdata = NULL,
                            type = c("nonrespondents", "respondents",
                                     "population", "response"),
                            scale = c("target", "model"), ...) {
  type <- match.arg(type)
  scale <- match.arg(scale)
  .need_converged(object)
  if (is.null(newdata)) {
    X <- object$full$X
    V <- object$full$V
  } else {
    tt <- object$terms
    mm <- function(t, xl) stats::model.matrix(t, stats::model.frame(
      t, newdata, na.action = stats::na.pass, xlev = xl))
    X <- mm(tt$outcome, tt$xlev_o)[, colnames(object$full$X), drop = FALSE]
    V <- mm(tt$response, tt$xlev_v)
    V <- if (isTRUE(object$heckman)) cbind(V, X) else V[, colnames(object$full$V), drop = FALSE]
  }
  out <- rep(NA_real_, nrow(X))
  ok <- stats::complete.cases(X, V)
  if (!any(ok)) return(out)
  d <- object$d
  if (scale == "model") d$g <- identity
  k <- .kernel(unname(object$xi), d, X[ok, , drop = FALSE], V[ok, , drop = FALSE])
  if (type != "response") {
    G <- .gmat(d, k$Y)
    e1 <- rowSums(k$W1 * G)
    e0 <- rowSums(k$W0 * G)
  }
  out[ok] <- switch(type, response = k$pi, respondents = e1,
                    nonrespondents = e0, population = k$pi * e1 + (1 - k$pi) * e0)
  out
}

#' Residuals of the respondents' model
#'
#' @param object A \code{ps_nmar} fit.
#' @param type \code{"response"}: \eqn{y_i - \hat E_R(Y \mid z_i)};
#'   \code{"pit"}: probability integral transform \eqn{\hat F_R(y_i \mid z_i)}
#'   (continuous outcomes).
#' @param ... Unused.
#' @return Numeric vector for the respondents.
#' @exportS3Method
#' @noRd
residuals.ps_nmar <- function(object, type = c("response", "pit"), ...) {
  type <- match.arg(type)
  .need_converged(object)
  d <- object$d
  x <- unname(object$xi)
  if (type == "pit") return(stats::setNames(.pit(x, d), d$rows))
  k <- .kernel(x, d)
  stats::setNames(d$y - rowSums(k$W1 * k$Y), d$rows)
}

#' @exportS3Method
#' @noRd
print.nmar_boot <- function(x, digits = 6L, ...) {
  cat("Parametric bootstrap (", x$type, "), B = ", x$B, " (", x$n_failed,
      " failed)\n\n", sep = "")
  tab <- rbind(Original = c(x$original, if ("Y1_PK" %in% names(x$mean)) c(Y1_PK = NA)),
               `Bootstrap mean` = x$mean, `Bootstrap SE` = x$se)
  if (!is.null(x$se_err)) tab <- rbind(tab, `SE of (Y - Ybar)` = x$se_err)
  print(signif(tab, digits))
  invisible(x)
}

#' @exportS3Method
#' @noRd
print.nmar_gof <- function(x, digits = 4L, ...) {
  if (!is.null(x$df)) {
    cat("Goodness of fit of the respondents' model: residual totals in ", x$G,
        " groups\nof fitted values, design-based variance\n\n  Wald = ",
        signif(x$statistic, digits), ", df = ", x$df, ", p = ",
        format.pval(unname(x$p.value), 3), "\n", sep = "")
    return(invisible(x))
  }
  cat("Goodness of fit of the respondents' model; parametric bootstrap, B =",
      x$B, "\n\n")
  print(signif(rbind(statistic = x$statistic, p.value = x$p.value), digits))
  if (!is.null(x$chisq)) {
    cat("\nHL against chi-squared with ", x$chisq[["df"]], " df: p = ",
        signif(x$chisq[["p.value"]], digits), "\n", sep = "")
  }
  invisible(x)
}
