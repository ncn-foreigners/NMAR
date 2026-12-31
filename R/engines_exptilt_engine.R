#' Exponential tilting with bootstrap standard errors
#'
#' Constructs a configuration for the exponential tilting estimator under
#' nonignorable nonresponse.
#' The estimator solves \eqn{S_2(\boldsymbol{\phi}, \hat{\boldsymbol{\gamma}}) = 0,} using nleqslv to apply EM algorithm.
#'
#' @param standardize logical; standardize the covariates (never the outcome) for
#'   numerical stability. Estimates do not change. Default \code{FALSE}.
#' @param on_failure character; what to do when the solver finds no solution:
#'   \code{"return"} gives a warning and \code{NA} for the estimate and the
#'   coefficients, \code{"error"} stops
#' @param variance_method character; one of  \code{"bootstrap"}, or \code{"none"}.
#' @param bootstrap_reps integer; number of bootstrap replicates when
#'   \code{variance_method = "bootstrap"} (default 50). Few replicates give an unstable
#'   standard error.
#' @param supress_warnings Logical; suppress variance-related warnings.
#' @param control Named list of control parameters passed to \code{nleqslv::nleqslv}.
#'   Common parameters include:
#'   \itemize{
#'     \item \code{maxit}: Maximum number of iterations (default: 150)
#'     \item \code{method}: Solver method - \code{"Newton"} or \code{"Broyden"} (default: \code{"Newton"})
#'     \item \code{global}: Global strategy - \code{"dbldog"}, \code{"pwldog"}, \code{"qline"}, \code{"gline"}, \code{"hook"}, or \code{"none"} (default: \code{"dbldog"})
#'     \item \code{xtol}: Tolerance for relative error in solution (default: 1e-8)
#'     \item \code{ftol}: Tolerance for function value (default: \code{stopping_threshold})
#'     \item \code{btol}: Tolerance for backtracking (default: 0.01)
#'     \item \code{allowSingular}: Allow singular Jacobians (default: \code{FALSE})
#'   }
#'   See \code{?nleqslv::nleqslv} for full details.
#' @param stopping_threshold Numeric; tolerance for the largest component of the
#'   score for centred covariates, divided by the sum of weights and by the standard
#'   deviation of the covariate (default \code{1e-6}). Values above \code{1e-4} are reduced to it
#'   with a warning.
#' @param family character; response model family, either \code{"logit"} or \code{"probit"},
#'   or a family object created by \code{logit_family()} / \code{probit_family()}.
#' @param y_dens Outcome density model (\code{"normal"}, \code{"lognormal"}, \code{"exponential"}, or \code{"binomial"}).
#' @param sample_size Integer; the largest number of rows that is used (default 100000).
#'   From larger data a random sample of this size is drawn, with the same share of
#'   respondents. A message tells when this happens. The standard error is then that of the
#'   subsample.
#' @param exact logical; \code{TRUE} always uses the outcomes of all respondents in the
#'   expectations of nonrespondents, see Details. This needs more time and memory. Default
#'   \code{FALSE}.
#' @details
#' \strong{Formula interface:} \code{y ~ outcome_covariates | response_covariates}.
#' The response model contains \code{y} and the covariates right of \code{|}. The
#' outcome density among respondents contains the covariates of both blocks, and a
#' covariate may stand in both. At least one covariate should stand only left of
#' \code{|}: it is the instrument (nonresponse instrumental variable), related to
#' \code{y} but not to response given \code{y} and the response covariates. Without
#' it the model is identified only by the assumed form of the density, and a warning
#' is given.
#'
#' The method is a propensity score adjustment for nonresponse that is not missing at random (NMAR).
#' It uses Maximum Likelihood Estimation (MLE), basing the likelihood on the observed part of the sample (\eqn{f(\boldsymbol{Y}_i | \delta_i = 1, \boldsymbol{X}_i)}). This model can be checked with the data of
#' respondents, and it must be correct: a wrong one biases the response model and the mean.
#' \code{\link{method_tilt}} has analytic standard errors and, for a normal outcome with a logit
#' link, the score of Morikawa and Kim (2021), which does not need a correct outcome model.
#' The propensity score is estimated by assuming an instrumental variable (\eqn{X_2}) that is independent of the response status given other covariates and the study variable.
#' Estimator calculates fractional imputation weights \eqn{w_i}.
#' The final estimator is a weighted average, where the weights are the inverse of the estimated response probabilities \eqn{\hat{\pi}_i}, satisfying the estimating equation:
#' \deqn{
#' \sum_{i \in \mathcal{R}} \frac{\boldsymbol{g}(\boldsymbol{Y}_i, \boldsymbol{X}_i ; \boldsymbol{\theta})}{\hat{\pi}_i} = 0,
#' }
#' where \eqn{\mathcal{R}} is the set of observed respondents.
#'
#' \strong{Large samples.} The expected score of each nonrespondent is a weighted mean over
#' the outcomes of all respondents. If the numbers of nonrespondents and of distinct outcomes
#' multiply to more than one million, and in bootstrap samples, the outcomes are replaced by
#' a grid of points. This approximation is an addition of this package and not part of
#' Riddles, Kim and Im (2016). Every outcome is shared between its four nearest points by
#' cubic interpolation, which keeps the total weight and the first three moments. For a
#' normal outcome the step is 1/15 of the residual standard deviation of the outcome model;
#' for a log-normal or exponential outcome the points are denser at small outcomes. In 144
#' simulated samples of 3000 units this changed the mean by at most 0.00002 standard
#' deviations of the outcome. The interpolation is not accurate for nonrespondents very far
#' from the outcomes of respondents (about 20 residual standard deviations). The method checks
#' this at the solution and then uses a finer grid or all outcomes. Formulas:
#' \code{vignette("exptilt_theory", package = "NMAR")}.
#' \code{diagnostics$grid_points} of the result contains the number of points.

#' @return An object for the argument \code{method} of \code{\link{nmar}}.
#'   This is a configuration list; it is not a fit. Pass it to \link{nmar}.
#'
#' @references
#' Minsun Kim Riddles, Jae Kwang Kim, Jongho Im
#' A Propensity-score-adjustment Method for Nonignorable Nonresponse
#' \emph{Journal of Survey Statistics and Methodology}, Volume 4, Issue 2, June 2016, Pages 215–245.
#'
#' @examples
#' \donttest{
#' generate_test_data <- function(
#'   n_rows = 500,
#'   n_cols = 1,
#'   case = 1,
#'   x_var = 0.5,
#'   eps_var = 0.9,
#'   a = 0.8,
#'   b = -0.2
#' ) {
#' # Generate X variables - fixed to match comparison
#'   X <- as.data.frame(replicate(n_cols, rnorm(n_rows, 0, sqrt(x_var))))
#'   colnames(X) <- paste0("x", 1:n_cols)
#'
#' # Generate Y - fixed coefficients to match comparison
#'   eps <- rnorm(n_rows, 0, sqrt(eps_var))
#'   if (case == 1) {
#' # Use fixed coefficient of 1 for all x variables to match: y = -1 + x1 + epsilon
#'     X$Y <- as.vector(-1 + as.matrix(X) %*% rep(1, n_cols) + eps)
#'   }
#'   else if (case == 2) {
#'     X$Y <- -2 + 0.5 * exp(as.matrix(X) %*% rep(1, n_cols)) + eps
#'   }
#'   else if (case == 3) {
#'     X$Y <- -1 + sin(2 * as.matrix(X) %*% rep(1, n_cols)) + eps
#'   }
#'   else if (case == 4) {
#'     X$Y <- -1 + 0.4 * as.matrix(X)^3 %*% rep(1, n_cols) + eps
#'   }
#'
#'   Y_original <- X$Y
#'
#' # Missingness mechanism - identical to comparison
#'   pi_obs <- 1 / (1 + exp(-(a + b * X$Y)))
#'
#' # Create missing values
#'   mask <- runif(nrow(X)) > pi_obs
#'   mask[1] <- FALSE # Ensure at least one observation is not missing
#'   X$Y[mask] <- NA
#'
#'   return(list(X = X, Y_original = Y_original))
#' }
#' res_test_data <- generate_test_data(n_rows = 500, n_cols = 1, case = 1)
#' x <- res_test_data$X
#'
#' exptilt_config <- method_exptilt(
#'   y_dens = 'normal',
#'   standardize = FALSE,
#'   family = 'logit',
#'   bootstrap_reps = 5
#' )
#' formula = Y ~ x1
#' res <- nmar(formula = formula, data = x, method = exptilt_config, trace_level = 1)
#' summary(res)
#' }
#' @keywords engine
#' @export
method_exptilt <- function(
    standardize = FALSE,
    on_failure = c("return", "error"),
    variance_method = c("bootstrap", 'none'),
    bootstrap_reps = 50,
    supress_warnings = FALSE,
    control = list(),
    family = c("logit", "probit"),
    y_dens = c("normal", "lognormal", "exponential", "binomial"),
    stopping_threshold = 1e-6,
    sample_size = 100000,
    exact = FALSE
    ) {
  on_failure <- match.arg(on_failure)
  variance_method <- match.arg(variance_method)
  family <- match.arg(family)
  y_dens <- match.arg(y_dens)

  validator_assert_logical(standardize, name = "standardize")
  validator_assert_choice(on_failure, choices = c("return", "error"), name = "on_failure")
  validator_assert_positive_integer(bootstrap_reps, name = "bootstrap_reps", is.finite = TRUE)
  validator_assert_logical(supress_warnings, name = "supress_warnings")
  validator_assert_choice(family, choices = c("logit", "probit"), name = "family")
  validator_assert_choice(y_dens, choices = c("normal", "lognormal", "exponential", "binomial"), name = "y_dens")
  validator_assert_choice(variance_method, choices = c("bootstrap", 'none'), name = "variance_method")
  validator_assert_number(stopping_threshold, name = "stopping_threshold", min = 0, max = Inf)
  validator_assert_list(control, name = "control")
  validator_assert_positive_integer(sample_size, name = "sample_size", is.finite = TRUE)
  validator_assert_logical(exact, name = "exact")

  engine <- list(
    standardize = standardize,
    on_failure = on_failure,
    variance_method = variance_method,
    bootstrap_reps = bootstrap_reps,
    supress_warnings = supress_warnings,
    control = control,
    prob_model_type = family,
    y_dens = y_dens,
    stopping_threshold = stopping_threshold,
    sample_size = sample_size,
    exact = exact
  )

  class(engine) <- c("nmar_engine_exptilt", "nmar_engine")
  engine

}
