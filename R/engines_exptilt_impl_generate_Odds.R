#' @exportS3Method NULL
generate_Odds.nmar_exptilt <- function(model, theta) {
  et_odds(model$family$linkinv(et_eta(model, theta)))
}

# Predictor of the response model for the covariates of each nonrespondent (rows) and the
# outcome of each respondent (columns); theta = (intercept, covariates, outcome). The
# matrix is built from its two parts, without a row of covariates for every pair.
et_eta <- function(model, theta) {
  theta <- as.numeric(theta)
  x <- as.matrix(model$data_0[, model$cols_delta, drop = FALSE])
  a <- rep(theta[1L], nrow(x))
  if (ncol(x)) a <- a + drop(x %*% theta[1L + seq_len(ncol(x))])
  outer(a, theta[length(theta)] * as.vector(model$y_1), "+")
}

et_odds <- function(p) {
  p <- pmin(pmax(p, .Machine$double.eps), 1 - .Machine$double.eps)
  (1 - p) / p
}
