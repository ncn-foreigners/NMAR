#' Variance-covariance for NMAR results
#'
#' @param object An object of class `nmar_result`.
#' @param ... Ignored.
#' @return A 1x1 numeric matrix (the variance of the primary estimate). For categorical
#'   outcomes, the covariance matrix of the shares.
#' @keywords result_param
#'
#' @export
vcov.nmar_result <- function(object, ...) {
  se <- nmar_result_get_se(object)
  if (length(se) > 1L) {
    nm <- nmar_result_get_estimate_name(object)
    return(object$estimate_vcov %||% matrix(NA_real_, length(se), length(se),
                                            dimnames = list(nm, nm)))
  }
  if (length(se) == 1 && is.finite(se)) {
    mat <- matrix(as.numeric(se)^2, 1, 1)
  } else {
    mat <- matrix(NA_real_, 1, 1)
  }
  nm <- nmar_result_get_estimate_name(object)
  dimnames(mat) <- list(nm, nm)
  mat
}


#' Wald confidence interval for NMAR results
#'
#' The interval of a mean is symmetric. For shares of \code{\link{method_categorical}} it is
#' computed on the logit scale, so that it lies between 0 and 1.
#'
#' @param object An object of class `nmar_result`.
#' @param parm Ignored.
#' @param level Confidence level.
#' @param ... Ignored.
#' @return A numeric matrix with confidence limits, one row per estimate.
#' @keywords result_param
#'
#' @export
confint.nmar_result <- function(object, parm, level = 0.95, ...) {
  nmar_check_level(level)
  se <- nmar_result_get_se(object)
  nm <- nmar_result_get_estimate_name(object)
  est <- nmar_result_get_estimate(object)
  alpha <- 1 - level
  col_names <- paste0(format(100 * c(alpha / 2, 1 - alpha / 2)), " %")
  inference <- nmar_result_get_inference(object)
  sample <- nmar_result_get_sample(object)
  if (isTRUE(sample$is_survey) && is.finite(inference$df)) {
    crit <- stats::qt(1 - alpha / 2, df = inference$df)
  } else {
    crit <- stats::qnorm(1 - alpha / 2)
  }
  ci <- nmar_ci(est, se, crit, inference$scale)
  dimnames(ci) <- list(nm, col_names)
  ci
}

# Symmetric interval, or on the logit scale for shares. In simulations of rare and common
# shares both had the same width and coverage (96-99%), but up to 72% of the symmetric
# intervals of a share of 0.07 contained negative values.
nmar_ci <- function(est, se, crit, scale = NULL) {
  est <- as.numeric(est)
  est[!is.finite(se)] <- NA_real_
  h <- cbind(-1, 1)[rep(1L, length(est)), , drop = FALSE] * crit * se
  if (!identical(scale, "logit")) return(unname(est + h))
  est[!is.na(est) & (est <= 0 | est >= 1)] <- NA_real_
  unname(matrix(stats::plogis(stats::qlogis(est) + h / (est * (1 - est))), ncol = 2L))
}

nmar_check_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) {
    stop("The confidence level must be a number between 0 and 1.", call. = FALSE)
  }
}

#' Tidy summary for NMAR results
#'
#' Return a data frame with the primary estimate and missingness-model coefficients.
#'
#' @param x An object of class `nmar_result`.
#' @param conf.level Confidence level for the primary estimate.
#' @param ... Ignored.
#' @return A data frame with one row per estimate and, when
#' available, additional rows for the response-model coefficients.
#' @keywords result_view
#' @method tidy nmar_result
#'
#' @export
tidy.nmar_result <- function(x, conf.level = 0.95, ...) {
  nmar_check_level(conf.level)
  est <- nmar_result_get_estimate(x)
  se <- nmar_result_get_se(x)
  nm <- nmar_result_get_estimate_name(x)
  inference <- nmar_result_get_inference(x)
  sample <- nmar_result_get_sample(x)
  if (isTRUE(sample$is_survey) && is.finite(inference$df)) {
    crit <- stats::qt(1 - (1 - conf.level) / 2, df = inference$df)
  } else {
    crit <- stats::qnorm(1 - (1 - conf.level) / 2)
  }
  ci <- nmar_ci(est, se, crit, inference$scale)
  rows <- list(data.frame(
    term = nm,
    estimate = as.numeric(est),
    std.error = se,
    conf.low = ci[, 1],
    conf.high = ci[, 2],
    component = "estimand",
    statistic = NA_real_,
    p.value = NA_real_,
    check.names = FALSE
  ))

  model <- nmar_result_get_model(x)
  beta <- model$coefficients
  if (!is.null(beta) && length(beta) > 0) {
    beta_vec <- as.numeric(beta)
    se_beta <- rep(NA_real_, length(beta_vec))
    stat <- pval <- rep(NA_real_, length(beta_vec))
    if (!is.null(model$vcov) && is.matrix(model$vcov)) {
      se_beta <- sqrt(diag(model$vcov))
      stat <- beta_vec / se_beta
      if (isTRUE(sample$is_survey) && is.finite(inference$df)) {
        pval <- 2 * stats::pt(-abs(stat), df = inference$df)
      } else {
        pval <- 2 * stats::pnorm(-abs(stat))
      }
    }
    beta_names <- names(beta)
    if (is.null(beta_names) || length(beta_names) != length(beta_vec) || anyNA(beta_names)) {
      beta_names <- paste0("coef", seq_along(beta_vec))
    }
    rows[[2]] <- data.frame(
      term = beta_names,
      estimate = beta_vec,
      std.error = se_beta,
      statistic = stat,
      p.value = pval,
      conf.low = rep(NA_real_, length(beta_vec)),
      conf.high = rep(NA_real_, length(beta_vec)),
      component = rep("response", length(beta_vec)),
      check.names = FALSE
    )
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Glance summary for NMAR results
#'
#' One-row diagnostics for NMAR fits.
#'
#' @param x An object of class `nmar_result`.
#' @param ... Ignored.
#' @return A one-row data frame with diagnostics and metadata. With a categorical outcome
#'   the estimate is \code{NA}: use \code{tidy()}.
#' @keywords result_view
#' @method glance nmar_result
#'
#' @export
glance.nmar_result <- function(x, ...) {
  est <- nmar_result_get_estimate(x)
  se <- nmar_result_get_se(x)
  if (length(est) > 1L) est <- se <- NA_real_
  inference <- nmar_result_get_inference(x)
  sample <- nmar_result_get_sample(x)
  diagnostics <- nmar_result_get_diagnostics(x)
  weights_info <- nmar_result_get_weights_info(x)
  if (isTRUE(sample$is_survey) && is.finite(inference$df)) {
    crit <- stats::qt(0.975, df = inference$df)
  } else {
    crit <- stats::qnorm(0.975)
  }
  ci <- c(NA_real_, NA_real_)
  if (is.finite(se)) ci <- as.numeric(est + c(-1, 1) * crit * se)
  data.frame(
    y_hat = as.numeric(est),
    std.error = se,
    conf.low = ci[1],
    conf.high = ci[2],
    converged = isTRUE(x$converged),
    trimmed_fraction = weights_info$trimmed_fraction %||% diagnostics$trimmed_fraction %||% NA_real_,
    variance_method = inference$variance_method,
    max_equation_residual = diagnostics$max_equation_residual %||% NA_real_,

    nobs = if (isTRUE(sample$is_survey)) sample$n_total else sample$n_subsample %||% sample$n_total,
    nobs_resp = sample$n_respondents,
    is_survey = isTRUE(sample$is_survey),
    check.names = FALSE
  )
}

#' Default coefficients for NMAR results
#'
#' @description Returns missingness-model coefficients.
#' @param object An `nmar_result` object.
#' @param ... Ignored.
#' @return A named numeric vector or `NULL`.
#' @keywords result_param
#'
#' @export
coef.nmar_result <- function(object, ...) {
  nmar_result_get_model(object)$coefficients
}

#' Default fitted values for NMAR results
#'
#' @description Returns fitted response probabilities.
#' @param object An `nmar_result` object.
#' @param ... Ignored.
#' @return A numeric vector (possibly length 0).
#' @keywords result_param
#'
#' @export
fitted.nmar_result <- function(object, ...) {
  fv <- object$extra$fitted_values %||% object$fitted_values
  if (is.null(fv) || length(fv) == 0) {
    return(numeric(0))
  }
  as.numeric(fv)
}

#' Extract weights from an `nmar_result`
#'
#' Return analysis weights stored in an `nmar_result` as either
#' probability-scale (summing to 1) or population-scale (summing to
#' `sample$n_total`). The function normalizes stored masses and attaches
#' informative attributes.
#'
#' The mean of the outcome with these weights is the reported mean for
#' \code{\link{method_calib}}, \code{\link{method_el}}, \code{\link{method_mbc}},
#' \code{\link{method_multirobust}}, \code{\link{method_exptilt}} and
#' \code{\link{method_selection}} without imputation.
#' \code{\link{method_tilt}}, \code{\link{method_semiparametric}},
#' \code{\link{method_categorical}} and \code{\link{method_selection}} with imputation also
#' use expected values for nonrespondents, so there both means differ.
#' \code{\link{method_induced_logit}} and \code{\link{method_exptilt_nonparam}} have no
#' weights; the result is \code{numeric(0)}.
#'
#' The weights are in the order of the respondents in the data and contain the sampling
#' weights. For standard errors that include their estimation use
#' \code{\link{nmar_replicate}}.
#'
#' @param object An `nmar_result` object.
#' @param scale One of `"probability"` (default) or `"population"`.
#' @param ... Additional arguments (ignored).
#'
#' @return Numeric vector of weights with length equal to the number of respondents.
#'
#' @keywords result_param
#' @export
weights.nmar_result <- function(object,
                                scale = c("probability", "population"),
                                ...) {
  scale <- match.arg(scale)
  if (!inherits(object, "nmar_result")) {
    stop("'object' must be of class 'nmar_result'", call. = FALSE)
  }

  info <- nmar_result_get_weights_info(object)
  w_unnorm <- info$values

  if (is.null(w_unnorm) || length(w_unnorm) == 0) {
    return(numeric(0))
  }

  w_unnorm <- as.numeric(w_unnorm)

  if (any(!is.finite(w_unnorm))) {
    stop("Non-finite weights detected in result object", call. = FALSE)
  }

  sum_w <- sum(w_unnorm)

  if (sum_w <= 0) {
    stop(sprintf("Invalid weight sum: %g", sum_w), call. = FALSE)
  }

  if (scale == "probability") {
    weights_out <- w_unnorm / sum_w
  } else {
    sample <- nmar_result_get_sample(object)
    N_pop <- sample$n_total

    if (is.null(N_pop) || !is.finite(N_pop) || N_pop <= 0) {
      stop(sprintf(
        "Invalid or missing N_pop in result object: %s",
        if (is.null(N_pop)) "NULL" else as.character(N_pop)
      ), call. = FALSE)
    }

    weights_out <- N_pop * w_unnorm / sum_w
  }

  attr(weights_out, "scale") <- scale
  attr(weights_out, "trimmed_fraction") <- info$trimmed_fraction
  if (scale == "population") {
    sample <- nmar_result_get_sample(object)
    attr(weights_out, "N_pop") <- sample$n_total
  }

  weights_out
}

#' Default formula for NMAR results
#'
#' Returns the estimation formula if available.
#'
#' @param x An `nmar_result` object.
#' @param ... Ignored.
#' @return A formula or `NULL`.
#' @keywords result_param
#' @export
formula.nmar_result <- function(x, ...) {
  x$meta$formula %||% NULL
}


#' Extract standard error for NMAR results
#'
#' Returns the standard error of the primary mean estimate.
#' @param object An `nmar_result` or subclass.
#' @param ... Ignored.
#' @return Numeric scalar.
#' @keywords result_param
#' @export
se <- function(object, ...) {
  UseMethod("se")
}

#' @exportS3Method se nmar_result
se.nmar_result <- function(object, ...) nmar_result_get_se(object)

#' Coefficient table for summary objects
#'
#' Returns a coefficients table (Estimate, Std. Error, statistic, p-value)
#' from a `summary_nmar_result*` object when missingness-model coefficients and a
#' variance matrix are available. If the summary does not carry missingness-model
#' coefficients, returns `NULL`.
#'
#' The statistic column is labelled "t value" when finite degrees of freedom
#' are present in survey designs, otherwise it is labelled "z value".
#'
#' @param object An object of class `summary_nmar_result` (or subclass).
#' @param ... Ignored.
#' @return A data.frame with rows named by coefficient, or `NULL` if not available.
#' @keywords result_view
#'
#' @export
coef.summary_nmar_result <- function(object, ...) {
  beta <- object$response_model
  if (is.null(beta) || length(beta) == 0) return(NULL)
  beta_names <- names(beta)
  beta_vec <- as.numeric(beta)
  se <- rep(NA_real_, length(beta_vec))
  if (!is.null(object$response_vcov) && is.matrix(object$response_vcov)) {
    se <- sqrt(diag(object$response_vcov))
  }
  stat <- beta_vec / se
  df <- object$df %||% NA_real_
  stat_label <- if (is.finite(df)) "t value" else "z value"
  pval <- if (is.finite(df)) 2 * stats::pt(-abs(stat), df = df) else 2 * stats::pnorm(-abs(stat))
  if (is.null(beta_names) || length(beta_names) != length(beta_vec) || anyNA(beta_names)) {
    beta_names <- paste0("coef", seq_along(beta_vec))
  }
  tab <- data.frame(y_hat = beta_vec, `Std. Error` = se, check.names = FALSE)
  tab[[stat_label]] <- stat
  p_label <- if (is.finite(df)) "Pr(>|t|)" else "Pr(>|z|)"
  tab[[p_label]] <- pval
  rownames(tab) <- beta_names
  tab
}

#' Confidence intervals for summary objects
#'
#' Returns Wald-style confidence intervals for missingness-model coefficients from
#' a `summary_nmar_result*` object. Uses t-quantiles when finite degrees of
#' freedom are available, otherwise normal quantiles.
#'
#' @param object An object of class `summary_nmar_result` (or subclass).
#' @param parm A specification of which coefficients are to be given confidence intervals,
#' either a vector of names or a vector of indices. By default, all coefficients are considered.
#' @param level The confidence level required.
#' @param ... Ignored.
#' @return A numeric matrix with columns giving lower and upper confidence limits for each parameter.
#' Row names correspond to coefficient names. Returns `NULL` if coefficients are unavailable.
#' @keywords result_view
#' @export
confint.summary_nmar_result <- function(object, parm, level = 0.95, ...) {
  nmar_check_level(level)
  beta <- object$response_model
  if (is.null(beta) || length(beta) == 0) return(NULL)
  beta_names <- names(beta)
  beta_vec <- as.numeric(beta)
  vc <- object$response_vcov
  if (is.null(vc) || !is.matrix(vc)) {
    idx <- seq_along(beta_vec)
    if (!missing(parm)) {
      if (is.character(parm)) idx <- match(parm, beta_names, nomatch = 0L) else idx <- as.integer(parm)
      idx <- idx[idx > 0 & idx <= length(beta_vec)]
      if (!length(idx)) return(NULL)
    }
    out <- cbind(`2.5 %` = rep(NA_real_, length(idx)), `97.5 %` = rep(NA_real_, length(idx)))
    rownames(out) <- if (!is.null(beta_names)) beta_names[idx] else paste0("coef", idx)
    return(out)
  }
  se <- sqrt(diag(vc))
  idx <- seq_along(beta_vec)
  if (!missing(parm)) {
    if (is.character(parm)) idx <- match(parm, beta_names, nomatch = 0L) else idx <- as.integer(parm)
    idx <- idx[idx > 0 & idx <= length(beta_vec)]
    if (!length(idx)) return(NULL)
  }
  alpha <- 1 - level
  df <- object$df %||% NA_real_
  crit <- if (is.finite(df)) stats::qt(1 - alpha / 2, df = df) else stats::qnorm(1 - alpha / 2)
  lo <- beta_vec[idx] - crit * se[idx]
  hi <- beta_vec[idx] + crit * se[idx]
  out <- cbind(lo, hi)
  colnames(out) <- paste0(format(100 * c(alpha / 2, 1 - alpha / 2)), " %")
  rownames(out) <- if (!is.null(beta_names)) beta_names[idx] else paste0("coef", idx)
  out
}
