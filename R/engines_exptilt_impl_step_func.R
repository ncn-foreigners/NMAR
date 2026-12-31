#' @exportS3Method NULL

# Score of the response model at theta: respondents, and nonrespondents with fractional
# weights of the respondents' outcomes
step_func <- function(model, theta) {
  theta_numeric <- as.numeric(theta)
  w1 <- model$design_weights[model$respondent_mask]
  w0 <- model$design_weights[!model$respondent_mask]
  x0 <- as.matrix(model$data_0[, model$cols_delta, drop = FALSE])

  X_obs_for_s_func <- cbind(model$data_1[, model$cols_delta], model$y_1)
  result_obs <- colSums(s_function(model, X_obs_for_s_func, theta_numeric) * w1)

  eta <- et_eta(model, theta_numeric)
  p <- model$family$linkinv(eta)
  dp <- if (identical(model$family$name, "logit")) p * (1 - p) else model$family$mu.eta(eta)

# Fractional weights of the respondents' outcomes (columns) for each nonrespondent (rows)
  C_safe <- pmax(abs(as.vector(model$C_matrix_nieobs)), .Machine$double.eps)
  W <- et_odds(p) * model$f_matrix_nieobs * w0 / rep(C_safe, each = nrow(x0))
  total <- pmax(rowSums(W), .Machine$double.eps)

# Expected score of each nonrespondent: -p' / (1 - p) times 1, x and y
  S <- -W * dp / pmax(1 - p, .Machine$double.eps)
  s0 <- rowSums(S)
  expected <- cbind(s0, x0 * s0, S %*% as.numeric(model$y_1)) * (w0 / total)

  unname(colSums(expected)) + result_obs
}
