#' Covariance of the response coefficients with the outcome regression estimated
#'
#' The response model uses \code{mu_hat}, which is estimated from respondents, so
#' the covariance of the logistic fit alone is too small. This is the sandwich
#' covariance of the stacked equations
#' \deqn{\sum w_i R_i (y_i - x_i'\xi) x_i = 0, \quad \sum w_i (R_i - p_i) z_i = 0,}
#' with \eqn{z_i = (1, x_{1i}, x_i'\xi)}. For a survey design the variance of the
#' total of the influence values comes from the design.
#'
#' @keywords internal
#' @noRd
il_stacked_response_vcov <- function(spec, mu_hat, beta_glm, weights = NULL, design = NULL) {
  X <- spec$mu_mat_full
  r <- as.numeric(spec$respondent_mask)
  y <- ifelse(r == 1, as.numeric(spec$model_frame[[spec$outcome]]), 0)
  w <- if (is.null(weights)) rep(1, length(r)) else as.numeric(weights)

  x1 <- spec$x1_mat_full
  x1 <- x1[, setdiff(colnames(x1), "(Intercept)"), drop = FALSE]
  Z <- cbind(rep(1, length(r)), x1, as.numeric(mu_hat))
  colnames(Z) <- c("(Intercept)", colnames(x1), IL_COL_MU_HAT)
  beta <- beta_glm[colnames(Z)]
  gamma <- beta[[IL_COL_MU_HAT]]
  p <- stats::plogis(drop(Z %*% beta))

# Units of the covariates must not affect the matrix inversions
  size <- function(M) {
    s <- sqrt(colMeans(M^2))
    ifelse(is.finite(s) & s > 0, s, 1)
  }
  size_z <- size(Z)
  X <- sweep(X, 2, size(X), "/")
  Zs <- sweep(Z, 2, size_z, "/")

  U_mu <- r * (y - r * as.numeric(mu_hat)) * X
  U_resp <- (r - p) * Zs
  v <- w * p * (1 - p)
  A_mu <- crossprod(X, w * r * X)
  A_resp <- crossprod(Zs, v * Zs)
# Derivative of the response equations with respect to xi, minus sign included
  A_cross <- crossprod(Zs, v * gamma * X)
  k <- ncol(Zs)
  A_cross[k, ] <- A_cross[k, ] - colSums(w * (r - p) * X) / size_z[[k]]

  influence <- tryCatch(
    t(solve(A_resp, t(U_resp) - A_cross %*% solve(A_mu, t(U_mu)))),
    error = function(e) NULL
  )
  if (is.null(influence)) return(NULL)
  influence <- sweep(influence, 2, size_z, "/")

  vc <- if (is.null(design)) {
    crossprod(influence)
  } else {
    as.matrix(stats::vcov(survey::svytotal(influence, design)))
  }
  dimnames(vc) <- list(colnames(Z), colnames(Z))
  vc
}
