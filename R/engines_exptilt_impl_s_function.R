#' @exportS3Method NULL
s_function.nmar_exptilt <- function(model, x, theta = model$theta) {
  # Scores of the respondents (rows) with covariates and outcome x
  X_full <- apply(cbind(1, x), 2, as.numeric)
  eta <- as.vector(X_full %*% as.numeric(theta))
  p <- pmax(model$family$linkinv(eta), .Machine$double.eps)
  (model$family$mu.eta(eta) / p) * X_full
}
