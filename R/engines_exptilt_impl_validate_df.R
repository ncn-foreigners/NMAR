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

# X, Y and Z are the model matrices of the covariates left and right of `|` and the outcome.
et_validate_df <- function(X, Y, Z) {
  shared <- intersect(colnames(Y), c(colnames(X), colnames(Z)))
  if (length(shared)) {
    stop("The outcome must not appear among the covariates: ", paste(shared, collapse = ", "),
         ".", call. = FALSE)
  }
  if (!anyNA(Y)) {
    stop("There are no nonrespondents: the outcome has no missing values.", call. = FALSE)
  }
  if (!NCOL(X) && !NCOL(Z)) stop("The formula has no covariates.", call. = FALSE)
  nmar_refuse_columns(list(X, Z), function(v) anyNA(v), "Missing values in: ")
  nmar_refuse_columns(list(X, Z, Y), function(v) any(is.infinite(v)), "Infinite values in: ")
  invisible(TRUE)
}

# Error that names the columns of matrices or data frames for which bad() is TRUE.
nmar_refuse_columns <- function(tables, bad, message) {
  names <- unlist(lapply(tables, function(M) {
    if (is.null(M)) return(NULL)
    colnames(M)[vapply(seq_len(ncol(M)), function(j) bad(M[, j, drop = TRUE]), TRUE)]
  }))
  if (length(names)) {
    stop(message, paste(unique(names), collapse = ", "), ".", call. = FALSE)
  }
}
