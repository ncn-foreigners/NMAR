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

# Warnings about solutions on which the estimate should not be based. In simulations
# (600 units, 48 samples for each setting) none came with 18% or more respondents and a
# residual standard deviation of the outcome model of 0.03 or more.
et_check_solution <- function(model) {
  a <- et_respondent_weights(model)
  top <- max(a) / sum(a)
  if (top > max(0.1, 5 / length(a))) {
    warning(sprintf("One respondent has %.0f%% of the total weight: ", 100 * top),
            "the estimate is not reliable.", call. = FALSE)
  }
  # expectations for a nonrespondent are weighted means over the respondents' outcomes
  W <- sweep(generate_Odds.nmar_exptilt(model, model$theta) * model$f_matrix_nieobs, 2L,
             pmax(as.vector(model$C_matrix_nieobs), .Machine$double.xmin), "/")
  donors <- rowSums(W)^2 / rowSums(W^2)
  few <- mean(!is.finite(donors) | donors < 3)
  if (few > 0.5) {
    warning(sprintf("For %.0f%% of the nonrespondents ", 100 * few), "fewer than 3 respondents ",
            "have an outcome that the outcome model allows, because its errors are very ",
            "small. The estimate can be biased; tilt_engine(\"riddles\") does not depend on ",
            "this.", call. = FALSE)
  }
}

#' @exportS3Method NULL
estim_mean.nmar_exptilt <- function(model) {
  w <- et_respondent_weights(model)
  sum(w * model$y_1) / sum(w)
}
