#' Outcome densities among respondents
#'
#' \code{fit} returns a model for the linear predictor, given a design matrix
#' with an intercept; \code{density} takes that linear predictor.
#'
#' @importFrom stats binomial dbinom
#' @keywords internal
#' @noRd
et_density_families <- function() {
  list(
    normal = list(
      fit = function(y, M) glm(y ~ M - 1, family = gaussian()),
      has_sigma = TRUE,
      density = function(y, eta, sigma) dnorm(y, mean = eta, sd = sigma)
    ),
    lognormal = list(
      fit = function(y, M) lm(log(y) ~ M - 1),
      has_sigma = TRUE,
      density = function(y, eta, sigma) dlnorm(y, meanlog = eta, sdlog = sigma)
    ),
    exponential = list(
      fit = function(y, M) glm(y ~ M - 1, family = Gamma(link = "log")),
      has_sigma = FALSE,
      density = function(y, eta, sigma) dexp(y, rate = 1 / exp(eta))
    ),
    binomial = list(
      fit = function(y, M) glm(y ~ M - 1, family = binomial(link = "logit")),
      has_sigma = FALSE,
      density = function(y, eta, sigma) dbinom(as.integer(y), size = 1, prob = plogis(eta))
    )
  )
}

#' Fit the outcome density among respondents
#'
#' The model is fitted on the numeric design matrix, so column names never have
#' to be valid R names. Columns collinear in the whole sample are dropped.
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
  fit <- dist$fit(as.numeric(model$y_1), M_obs)
  beta <- setNames(as.numeric(coef(fit)), colnames(M_obs))
  sigma <- if (dist$has_sigma) sd(resid(fit)) else NULL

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

generate_conditional_density_matrix <- function(model) {
  et_density_matrix(model, model$data_for_y_unobs)
}

generate_C_matrix <- function(model) {
  matrix(colSums(et_density_matrix(model, model$data_for_y_obs)), ncol = 1)
}
