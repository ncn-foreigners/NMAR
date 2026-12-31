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

# Expected score of each nonrespondent: -p' / (1 - p) times 1, x and y
  m <- et_moments(model, theta_numeric)
  total <- m[, 1L]
  total[total == 0] <- .Machine$double.xmin
  expected <- -cbind(m[, 2L], x0 * m[, 2L], m[, 3L]) * (w0 / total)

  unname(colSums(expected)) + result_obs
}
