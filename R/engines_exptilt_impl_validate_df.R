#' @exportS3Method NULL

# An instrument adds a dimension to the response covariates.
et_check_instrument <- function(X, Z) {
  D <- cbind(rep(1, nrow(Z)), Z)
  if (length(nmar_independent_columns(cbind(D, X))) <= length(nmar_independent_columns(D))) {
    warning("There is no instrument, a covariate that varies and stands only left of `|`. ",
            "The model is identified only by the assumed form of the outcome density, and ",
            "the estimate can be far off.", call. = FALSE)
  }
}

et_validate_df <- function(X, Y, Z) {


  is_X_empty <- is.null(X) || nrow(X) == 0 || ncol(X) == 0
  is_Y_empty <- is.null(Y) || nrow(Y) == 0 || ncol(Y) == 0
  is_Z_empty <- is.null(Z) || nrow(Z) == 0 || ncol(Z) == 0

# --- The outcome must not be a covariate; X and Z may share columns ---

  shared <- intersect(colnames(Y), c(colnames(X), colnames(Z)))
  if (length(shared) > 0) {
    stop("Validation Error (1): The outcome must not appear among the covariates: ",
         paste(shared, collapse = ", "))
  }

# --- At least 1 NA in Y ---


  if (!is_Y_empty) {
    if (!any(is.na(Y))) {
      stop("There are no nonrespondents: the outcome has no missing values.", call. = FALSE)
    }
  }

# --- At least one of X or Z is not empty ---


  if (is_X_empty && is_Z_empty) {
    stop("Validation Error (3): Both X and Z are empty. At least one must be non-empty.")
  }

# --- Any NA in X, Z ---

  if (!is_X_empty && any(is.na(X))) {
    stop("Validation Error (4): X contains NA values.")
  }

  if (!is_Z_empty && any(is.na(Z))) {
    stop("Validation Error (4): Z contains NA values.")
  }

# --- Finite numeric values in X, Y (observed), Z ---

  if (!is_X_empty) {
    if (!is.numeric(X)) {
      stop("Validation Error (5): X must be numeric.")
    }
    if (any(!is.finite(X))) {
      stop("Validation Error (5): X contains non-finite values.")
    }
  }

  if (!is_Z_empty) {
    if (!is.numeric(Z)) {
      stop("Validation Error (5): Z must be numeric.")
    }
    if (any(!is.finite(Z))) {
      stop("Validation Error (5): Z contains non-finite values.")
    }
  }

  if (!is_Y_empty) {
    if (!is.numeric(Y)) {
      stop("Validation Error (5): Y must be numeric.")
    }
    y_obs <- Y[!is.na(Y)]
    if (length(y_obs) > 0 && any(!is.finite(y_obs))) {
      stop("Validation Error (5): Observed Y contains non-finite values.")
    }
  }

  return(invisible(TRUE))
}
