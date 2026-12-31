#' Identifier of a method
#'
#' Returns the identifier of an object made by \code{method_calib()} or another function
#' \code{method_*()}.
#'
#' @param x Result of a function \code{method_*()}.
#' @return A single character string, e.g. "empirical_likelihood".
#'
#' @keywords engine_view
#'
#' @export
engine_name <- function(x) {
  UseMethod("engine_name")
}

#' @keywords engine_view
#' @export
engine_name.nmar_engine <- function(x) "nmar_engine"

#' @keywords engine_view
#' @export
engine_name.nmar_engine_el <- function(x) "empirical_likelihood"

#' @keywords engine_view
#' @export
engine_name.nmar_engine_exptilt <- function(x) "exponential_tilting"

#' @keywords engine_view
#' @export
engine_name.nmar_engine_exptilt_nonparam <- function(x) "exponential_tilting_nonparam"

#' @keywords engine_view
#' @export
engine_name.nmar_engine_induced_logit <- function(x) "induced_logistic"


#' @keywords internal
s3_engine_label <- function(name) {
  switch(name,
    empirical_likelihood = "Empirical Likelihood (EL)",
    exponential_tilting = "Exponential Tilting (ET)",
    exponential_tilting_nonparam = "Exponential Tilting (nonparametric)",
    induced_logistic = "Induced Logistic Regression",
    calibration = "Calibration Weighting",
    tilting = "Exponential Tilting (analytic variance)",
    selection = "Selection Model",
    categorical_tilting = "Exponential Tilting (categorical outcome)",
    multiple_bias_calibration = "Multiple Bias Calibration",
    multiply_robust_calibration = "Multiply Robust Calibration",
    semiparametric = "Semiparametric Response Model",
    name
  )
}

# Name of the method for the results of engine_name(), for the line with the call.
.method_of_label <- function(name) {
  k <- c(empirical_likelihood = "el", exponential_tilting = "exptilt",
         exponential_tilting_nonparam = "exptilt_nonparam", induced_logistic = "induced_logit",
         calibration = "calib", tilting = "tilt", selection = "selection",
         semiparametric = "semiparametric", categorical_tilting = "categorical",
         multiple_bias_calibration = "mbc", multiply_robust_calibration = "multirobust")
  if (is.null(name) || !name %in% names(k)) return("<method>")
  m <- k[[name]]
  if (m %in% .methods_plain) paste0("\"", m, "\"") else paste0("method_", m, "(...)")
}

#' @keywords internal
s3_is_scalar <- function(x) is.atomic(x) && length(x) == 1L

#' @keywords internal
s3_fmt_val <- function(x) {
  if (is.null(x)) return("<NULL>")
  if (is.numeric(x) && s3_is_scalar(x)) {
    if (is.nan(x)) return("NaN")
    if (is.infinite(x)) return(if (x > 0) "Inf" else "-Inf")
    return(format(x, digits = 6))
  }
  if (is.logical(x) && s3_is_scalar(x)) return(if (x) "TRUE" else "FALSE")
  if (is.character(x) && s3_is_scalar(x)) return(x)
  if (is.list(x) && !is.null(x$name) && is.character(x$name)) return(x$name)
  if (is.function(x)) return("<fn>")
  if (is.atomic(x) && length(x) > 1L) return(sprintf("[%d]", length(x)))
  if (is.list(x)) return(sprintf("<list:%d>", length(x)))
  "<value>"
}

#' @keywords internal
s3_engine_display_keys <- function(x) {
  cls <- class(x)
  out <- c("standardize", "variance_method")
  if ("nmar_engine_el" %in% cls) {
    out <- c(out, "family", "trim_cap")
  } else if ("nmar_engine_exptilt" %in% cls) {
    out <- c(out, "prob_model_type", "y_dens", "optim_method", "min_iter", "max_iter", "tol_value")
  } else if ("nmar_engine_exptilt_nonparam" %in% cls) {
    out <- c(out, "refusal_col", "max_iter", "tol_value")
  } else if ("nmar_engine_induced_logit" %in% cls) {
    out <- c(out, "on_failure", "survey_design_policy", "keep_fits")
  } else if ("nmar_engine_method" %in% cls) {
    out <- c(out, "link", "score", "estimator", "reduce", "imputation", "outcome_model",
             "interactions", "response", "pairs", "bandwidth")
  }
  out
}

# Options of an engine of engines_methods.R as fields; lists of models by their names.
.show_options <- function(x) {
  o <- x$options
  link <- if (is.null(o$links)) x$args$link else o$links
  if (!is.null(o$pairs)) link <- vapply(o$pairs, function(p) p$link %||% link, "")
  for (j in c("response", "pairs")) if (!is.null(o[[j]])) {
    o[[j]] <- paste0(length(o[[j]]), if (!is.null(names(o[[j]])))
      paste0(" (", paste(.model_names(o[[j]]), collapse = ", "), ")"))
  }
  x[names(o)] <- o
  x$link <- paste(unique(link), collapse = ", ")
  x
}

#' Print method for the options of a method
#'
#' Compact summary for `nmar_engine` objects.
#'
#' @param x Result of a function \code{method_*()}.
#' @param ... Unused.
#' @return `x`, invisibly.
#'
#' @keywords engine_view
#'
#' @export
print.nmar_engine <- function(x, ...) {
  nm <- engine_name(x)
  if (inherits(x, "nmar_engine_method")) x <- .show_options(x)
  cat("NMAR method: ", s3_engine_label(nm), "\n", sep = "")

  keys <- intersect(s3_engine_display_keys(x), names(x))
  if (length(keys)) {
    for (k in keys) {
      val <- x[[k]]
      if (identical(k, "variance_method") && is.character(val) && val == "bootstrap" && !is.null(x$bootstrap_reps)) {
        cat(sprintf("  %-18s %s (reps = %s)\n", paste0(k, ":"), s3_fmt_val(val), s3_fmt_val(x$bootstrap_reps)))
      } else if (identical(k, "trim_cap") && isTRUE(is.infinite(val))) {
        cat(sprintf("  %-18s %s\n", paste0(k, ":"), "Inf"))
      } else {
        cat(sprintf("  %-18s %s\n", paste0(k, ":"), s3_fmt_val(val)))
      }
    }
  }

  st <- x$start
  if (!is.null(st) && is.list(st)) {
    kinds <- character()
    if (!is.null(st$beta)) kinds <- c(kinds, "beta")
    if (!is.null(st$z) && !is.null(st$W)) {
      kinds <- c(kinds, "z/W")
    } else if (!is.null(st$z)) {
      kinds <- c(kinds, "z")
    } else if (!is.null(st$W)) {
      kinds <- c(kinds, "W")
    }
    if (!is.null(st$lambda)) kinds <- c(kinds, "lambda")
    if (length(kinds)) {
      cat(sprintf("\nstart: %s\n", paste(kinds, collapse = ", ")))
    }
  }

  cat("\nUse engine_config(x) for full parameters.\n")
  invisible(x)
}

#' One line with the options of a method
#'
#' Returns a single line with the options of a method.
#'
#' @param x Result of a function \code{method_*()}.
#' @param ... Unused.
#' @return A length-1 character vector.
#'
#' @keywords engine_view
#'
#' @export
format.nmar_engine <- function(x, ...) {
  nm <- s3_engine_label(engine_name(x))
  if (inherits(x, "nmar_engine_method")) x <- .show_options(x)
  keys <- intersect(s3_engine_display_keys(x), names(x))
  parts <- character()
  for (k in keys) {
    val <- x[[k]]
    v <- if (identical(k, "variance_method") && is.character(val) && val == "bootstrap" && !is.null(x$bootstrap_reps)) {
      sprintf("bootstrap(%s)", s3_fmt_val(x$bootstrap_reps))
    } else if (identical(k, "trim_cap") && isTRUE(is.infinite(val))) {
      "Inf"
    } else {
      s3_fmt_val(val)
    }
    parts <- c(parts, sprintf("%s=%s", k, v))
  }
  paste0(nm, ": ", paste(parts, collapse = ", "))
}

#' Options of a method as a list
#'
#' @param x Result of a function \code{method_*()}.
#' @return A named list of configuration fields.
#' @keywords engine_view
#'
#' @export
engine_config <- function(x) {
  UseMethod("engine_config")
}

#' @export
engine_config.nmar_engine <- function(x) {
  out <- x
  attr(out, "class") <- NULL
  out
}
