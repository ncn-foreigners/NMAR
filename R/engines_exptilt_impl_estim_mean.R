#' Estimated response probabilities of respondents
#' @keywords internal
#' @noRd
et_response_probabilities <- function(model) {
  z <- as.matrix(model$data_1[, model$cols_delta, drop = FALSE])
  eta <- drop(cbind(1, z, as.numeric(model$data_1[, model$col_y])) %*% as.numeric(model$theta))
  pmax(as.numeric(model$family$linkinv(eta)), .Machine$double.eps)
}

#' Design weight divided by the response probability, for respondents
#' @keywords internal
#' @noRd
et_respondent_weights <- function(model) {
  model$design_weights[model$respondent_mask] / et_response_probabilities(model)
}

#' @exportS3Method NULL
estim_mean.nmar_exptilt <- function(model) {
  w <- et_respondent_weights(model)
  sum(w * model$y_1) / sum(w)
}
