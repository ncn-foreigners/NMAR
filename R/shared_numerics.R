#' NMAR numeric settings
#'
#' @details
#' Centralized access to numeric thresholds used across the package.
#'
#' - `nmar.eta_cap`: scalar > 0. Caps the response-model linear predictor
#' to avoid extreme link values in Newton updates. Default 50.
#' - `nmar.grad_eps`: finite-difference step size epsilon for numeric
#' gradients of smooth functionals. Default 1e-6.
#' - `nmar.grad_d`: relative step adjustment for numeric gradients.
#' Default 1e-3.
#'
#' @return A named list with entries `eta_cap`, `grad_eps`, and `grad_d`.
#' @keywords internal
nmar_get_numeric_settings <- function() {
  eta_cap <- getOption("nmar.eta_cap", default = 50)
  if (!is.numeric(eta_cap) || length(eta_cap) != 1L || !is.finite(eta_cap) || eta_cap <= 0) eta_cap <- 50
  grad_eps <- getOption("nmar.grad_eps", default = 1e-6)
  if (!is.numeric(grad_eps) || length(grad_eps) != 1L || !is.finite(grad_eps) || grad_eps <= 0) grad_eps <- 1e-6
  grad_d <- getOption("nmar.grad_d", default = 1e-3)
  if (!is.numeric(grad_d) || length(grad_d) != 1L || !is.finite(grad_d) || grad_d <= 0) grad_d <- 1e-3
  list(eta_cap = eta_cap, grad_eps = grad_eps, grad_d = grad_d)
}

#' Weighted linear algebra
#'
#' Compute X' diag(w) X efficiently. If w >= 0, use SPD crossprod(X*sqrt(w)).
#' Otherwise, fall back to X' (diag(w) X) via crossprod(X, X*w).
#'
#' @keywords internal
shared_weighted_gram <- function(X, w) {
  w <- as.numeric(w)
  if (length(w) != nrow(X)) stop("shared_weighted_gram: length(w) must equal nrow(X)", call. = FALSE)
  if (all(is.finite(w)) && all(w >= 0)) {
    crossprod(X * sqrt(w))
  } else {
    crossprod(X, X * w)
  }
}

#' @keywords internal
shared_weighted_Xty <- function(X, w, y) {
# Compute X' (w * y) with elementwise row weights
  w <- as.numeric(w)
  y <- as.numeric(y)
  if (length(w) != nrow(X) || length(y) != nrow(X)) stop("shared_weighted_Xty: lengths must match nrow(X)", call. = FALSE)
  crossprod(X, w * y)
}

#' @keywords internal
shared_weighted_XtY <- function(X, w, Y) {
# Compute X' (diag(w) Y) efficiently via row-wise scaling of Y
  w <- as.numeric(w)
  if (length(w) != nrow(X) || nrow(Y) != nrow(X)) stop("shared_weighted_XtY: nrow mismatch", call. = FALSE)
  crossprod(X, sweep(Y, 1, w, "*"))
}

#' Indices of a maximal set of linearly independent columns, first ones preferred
#' @keywords internal
#' @noRd
nmar_independent_columns <- function(M) {
  if (ncol(M) == 0L) return(integer(0))
  q <- qr(M)
  sort(q$pivot[seq_len(q$rank)])
}
