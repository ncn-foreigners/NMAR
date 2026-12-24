#' Outcome densities among respondents
#'
#' \code{fit} returns a model for the linear predictor, given a design matrix
#' with an intercept and weights; \code{density} takes that linear predictor.
#'
#' @importFrom stats dbinom quasibinomial
#' @keywords internal
#' @noRd
et_density_families <- function() {
  list(
    normal = list(
      fit = function(y, M, w) glm(y ~ M - 1, family = gaussian(), weights = w),
      has_sigma = TRUE,
      density = function(y, eta, sigma) dnorm(y, mean = eta, sd = sigma)
    ),
    lognormal = list(
      fit = function(y, M, w) lm(log(y) ~ M - 1, weights = w),
      has_sigma = TRUE,
      density = function(y, eta, sigma) dlnorm(y, meanlog = eta, sdlog = sigma)
    ),
    exponential = list(
      fit = function(y, M, w) glm(y ~ M - 1, family = Gamma(link = "log"), weights = w),
      has_sigma = FALSE,
      density = function(y, eta, sigma) dexp(y, rate = 1 / exp(eta))
    ),
    binomial = list(
# Same estimates as binomial(), which warns about noninteger weights
      fit = function(y, M, w) glm(y ~ M - 1, family = quasibinomial(link = "logit"), weights = w),
      has_sigma = FALSE,
      density = function(y, eta, sigma) dbinom(as.integer(y), size = 1, prob = plogis(eta))
    )
  )
}

#' Fit the outcome density among respondents
#'
#' The model is fitted on the numeric design matrix, so column names never have
#' to be valid R names. Design weights enter the coefficients and the residual
#' variance, so the density refers to the population. Columns collinear in the whole sample are dropped.
#'
#' @param model An internal exptilt object
#' @keywords internal
generate_conditional_density <- function(model) {
  dist <- et_density_families()[[model$y_dens]]
  design <- function(x) cbind(`(Intercept)` = rep(1, nrow(x)), as.matrix(x))

  M_obs <- design(model$data_for_y_obs)
  used <- et_independent_columns(rbind(M_obs, design(model$data_for_y_unobs)))
  dropped <- setdiff(colnames(M_obs), used)
  M_obs <- M_obs[, used, drop = FALSE]
  lost <- setdiff(used, et_independent_columns(M_obs))
  if (length(lost) > 0) {
    stop("The outcome model cannot be estimated from respondents: ", paste(lost, collapse = ", "),
         " varies only among nonrespondents or is collinear among respondents.", call. = FALSE)
  }
  w <- model$design_weights[model$respondent_mask]
  w <- w / mean(w)
  fit <- dist$fit(as.numeric(model$y_1), M_obs, w)
  beta <- setNames(as.numeric(coef(fit)), colnames(M_obs))
  sigma <- if (dist$has_sigma) sqrt(sum(w * resid(fit, type = "response")^2) / sum(w)) else NULL

  linear_predictor <- function(x) drop(design(x)[, used, drop = FALSE] %*% beta)

  structure(list(
    density_model = fit,
    linear_predictor = linear_predictor,
    density_of_eta = function(y, eta) dist$density(y, eta, sigma),
    density_function = function(y, x) dist$density(y, linear_predictor(x), sigma),
    dropped = dropped,
    chosen_distribution = model$y_dens,
    num_of_coefs = length(beta) + dist$has_sigma
  ), class = "nmar_density_response")
}

#' Names of a maximal set of linearly independent columns, first ones preferred
#' @keywords internal
#' @noRd
et_independent_columns <- function(M) {
  q <- qr(M)
  colnames(M)[sort(q$pivot[seq_len(q$rank)])]
}

#' Density of every respondent's y (columns) given covariates (rows)
#' @keywords internal
#' @noRd
et_density_matrix <- function(model, x) {
  eta <- model$density$linear_predictor(x)
  matrix(
    outer(eta, as.numeric(model$y_1), function(eta, y) model$density$density_of_eta(y, eta)),
    nrow = length(eta), ncol = length(model$y_1)
  )
}

# Weights that turn respondents' y into draws from f(y | x_i, R = 1) are
# proportional to w_j f(y_j | x_i) / C_j with C_j = sum_k w_k f(y_j | x_k)
generate_conditional_density_matrix <- function(model) {
  w <- model$design_weights[model$respondent_mask]
  sweep(et_density_matrix(model, model$data_for_y_unobs), 2, w, "*")
}

generate_C_matrix <- function(model) {
  w <- model$design_weights[model$respondent_mask]
  matrix(colSums(w * et_density_matrix(model, model$data_for_y_obs)), ncol = 1)
}
