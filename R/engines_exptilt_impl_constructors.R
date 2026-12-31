#' @keywords internal
new_nmar_result_exptilt <- function(estimate, se, coefficients
# , vcov
                                    , model,
                                    converged = TRUE, weights = NULL,
                                    variance_message = NA_character_) {
  outcome_name <- model$col_y %||% NA_character_
  n_total <- model$original_weight_sum %||% NA_real_
  n_resp <- sum(model$respondent_mask)

  diagnostics <- list(
    loss_value = model$loss_value,
    iterations = model$iterations,
    last_iterate = model$last_iterate,
    variance_method = model$variance_method,
    bootstrap_reps = model$bootstrap_reps,
    control = model$control,
    stopping_threshold = model$stopping_threshold,
    sampling_performed = model$sampling_performed %||% FALSE,
    sample_size = model$sample_size %||% NA_integer_,
    grid_points = if (isTRUE(model$support$grid)) length(model$support$y),
    original_n_total = model$original_n_total %||% NA_integer_,
    original_n_resp = model$original_n_resp %||% NA_integer_,
    original_n_nonresp = model$original_n_nonresp %||% NA_integer_
  )


  is_survey <- isTRUE(model$is_survey) || inherits(model$design, "survey.design")
  sample <- list(
    n_total = n_total,
    n_respondents = n_resp,
    is_survey = is_survey,
    design = if (is_survey) model$design else NULL
  )
# With a subsample n_total still refers to all rows: the population scale of the weights needs it
  if (isTRUE(model$sampling_performed)) sample$n_subsample <- nrow(model$data)

  inference <- list(
    variance_method = model$variance_method %||% NA_character_,
    df = NA_real_,
    message = variance_message,
    used_pseudoinverse = FALSE,
    used_ridge = FALSE
  )

  meta <- list(
    engine_name = "exponential_tilting",
    call = model$call %||% NULL,
    formula = model$formula %||% NULL
  )

  coeffs_vec <- coefficients %||% NULL
# vcov_mat <- vcov %||% NULL

# Compute fitted values (respondent-level predicted response probabilities)
  fitted_vals <- if (isTRUE(converged)) et_response_probabilities(model) else NULL

# Matrices with a row for each nonrespondent are large and not needed after the fit
  model[c("f_matrix_nieobs", "kernel")] <- NULL

  result <- new_nmar_result(
    estimate = estimate,
    estimate_name = outcome_name,
    se = se,
    converged = converged,
    model = list(
      coefficients = coeffs_vec
# ,vcov = vcov_mat
    ),
    weights_info = list(values = weights, trimmed_fraction = NA_real_),
    sample = sample,
    inference = inference,
    diagnostics = diagnostics,
    meta = meta,
    extra = list(
      bootstrap_reps = model$bootstrap_reps,
      variance_method = model$variance_method,
      loss_value = model$loss_value,
      iterations = model$iterations,
      fitted_values = fitted_vals,
      raw = list(model = model)
    ),
    class = "nmar_result_exptilt"
  )

  result
}
