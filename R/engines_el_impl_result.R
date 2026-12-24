# Result of el_engine() from the output of el_estimator_core().
el_build_result <- function(core, inputs, args, call) {
  x <- core$x
  des <- if (inherits(inputs$analysis_data, "survey.design")) inputs$analysis_data
  new_nmar_result(
    estimate = core$y_hat, se = core$se, estimate_name = inputs$outcome_expr,
    converged = core$converged,
    model = list(coefficients = core$coefficients, vcov = core$vcov,
                 nuisance = core$nuisance),
    weights_info = list(values = core$weights %||% numeric(0),
                        trimmed_fraction = core$diagnostics$trimmed_fraction),
    sample = list(n_total = x$N, n_respondents = sum(x$R), is_survey = !is.null(des),
                  design = des, n = if (is.null(des)) x$N else x$n,
                  sum_weights = if (is.null(des)) x$N else sum(x$w),
                  size_given = !is.null(des) && !is.null(args$n_total)),
    inference = list(variance_method = args$variance_method,
                     df = if (is.null(des)) NA_real_ else
                       tryCatch(survey::degf(des), error = function(e) NA_real_),
                     message = core$se_message),
    diagnostics = core$diagnostics,
    meta = list(engine_name = "empirical_likelihood", call = call,
                formula = args$formula),
    extra = list(fit = core$fit, fitted_values = core$fitted_values),
    class = c("nmar_result_el", "nmar_result_method"))
}
