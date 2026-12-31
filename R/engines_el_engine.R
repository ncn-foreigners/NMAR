#' Empirical likelihood
#'
#' Estimates a population mean under nonignorable nonresponse by empirical likelihood
#' (Qin, Leung and Shao, 2002). No model for the outcome is needed. Use it with
#' \code{\link{nmar}}.
#'
#' @details
#' \strong{Formula:} \code{y ~ a | b}. The response probability depends on \code{y},
#' which is \code{NA} for nonrespondents, and on the covariates \code{b}. The means of
#' the auxiliary variables \code{a} are reproduced. Covariates that should do both
#' stand in both blocks, e.g. \code{y ~ x1 + x2 | x1}. This is recommended for every
#' response covariate that is known for nonrespondents or has a known mean. A covariate
#' only right of \code{|} is needed for respondents only, but its coefficient is then
#' often poorly identified, which gives large standard errors.
#'
#' \strong{Assumptions:}
#' \itemize{
#' \item The response model is correct, including the link.
#' \item Auxiliary variables that are not in the response model (instruments) are
#' related to \code{y}, but do not affect response given \code{y} and \code{b}.
#' }
#' There is no protection against a wrong response model.
#'
#' \strong{Method:} with design weights \eqn{d_i} (1 for data frames) and response
#' probabilities \eqn{p_i}, respondents get the weights \eqn{d_i k_i / p_i}. The factors
#' \eqn{k_i > 0} reproduce the population size and the auxiliary means, and the response
#' coefficients minimize an empirical likelihood distance of \eqn{k_i} from 1. With as
#' many auxiliary variables as response coefficients besides the intercept all
#' \eqn{k_i = 1}, and the result equals \code{\link{method_calib}}. The mean is divided
#' by the sum of the weights.
#'
#' For data frames this is the estimator of Qin, Leung and Shao (2002). For survey
#' designs it is a design-weighted version in the spirit of Chen and Sitter (1999) and
#' Wu (2005).
#'
#' \strong{Auxiliary means}: if \code{auxiliary_means = NULL} they are estimated from the
#' sample, which needs \code{a} for nonrespondents. Data of respondents only (no
#' \code{NA} in the outcome) need \code{n_total} and \code{auxiliary_means}.
#'
#' \strong{Identification}: there must be at least as many linearly independent
#' auxiliary variables as response coefficients besides the intercept (\code{y} has one
#' of them). So \code{y ~ x1 | x1} is not identified, while \code{y ~ x1 + x2 | x1} is.
#' Without identification or without a solution the estimate is \code{NA} with a warning.
#'
#' \strong{Several solutions:} the equations can have more than one, mostly with a
#' skewed outcome. The one found from response at random is used, with a warning.
#' \code{diagnostics$roots} has all of them.
#'
#' \strong{Standard errors:} \code{"linearization"} is analytic and includes the
#' estimation of the response model and of auxiliary means. With many auxiliary
#' variables and few respondents it is too small: with 8 extra ones and 300 units by up
#' to 17\% in simulations. \code{"bootstrap"} resamples rows, or uses replicate weights
#' of the suggested package \pkg{svrep} for survey designs. It is needed if weights
#' are trimmed. It runs sequentially unless a \code{future::plan()} with several workers
#' is set and \pkg{future.apply} is installed; the option \code{nmar.bootstrap_apply}
#' (\code{"auto"}, \code{"base"} or \code{"future"}) controls this.
#'
#' @param family Response model: \code{"logit"} (default), \code{"probit"},
#'   \code{"cloglog"} or a list with \code{name}, \code{linkinv}, \code{mu.eta}, \code{score_eta} and optionally
#'   \code{d2mu.deta2}.
#' @param standardize Not used any more; results do not depend on the units.
#' @param trim_cap Largest weight (\code{Inf}: no trimming), on the scale where the
#'   weights sum to the respondents' design weights, i.e. have mean 1 for data frames.
#' @param on_failure If there is no solution: \code{"return"} a result with \code{NA} and
#'   a warning, or \code{"error"}.
#' @param variance_method \code{"linearization"} (default), \code{"bootstrap"} or
#'   \code{"none"}.
#' @param bootstrap_reps Number of bootstrap replicates.
#' @param auxiliary_means Known population means of the auxiliary variables as a named
#'   vector with the names of the model matrix, e.g. \code{sexF} for level \code{F} of
#'   the factor \code{sex} or \code{I(x^2)}, without the intercept. Means estimated from
#'   another, independent survey: the result of \code{survey::svymean()} or
#'   \code{\link{nmar_totals}(means, vcov = )}. The analytic standard error then includes
#'   their sampling error; the bootstrap takes them as known.
#' @param control List with any of \code{maxit} (iterations) and \code{tol} (tolerance).
#'   Parameters of the solver used until version 0.3.0 are ignored with a warning.
#' @param strata_augmentation Reproduce also the shares of the strata of a survey design
#'   (Wu, 2005)? Skipped with a warning for data of respondents only, because their
#'   shares are not those of the population. To use known shares, put the stratum left
#'   of \code{|} and give them in \code{auxiliary_means}.
#' @param n_total Population size: for data frames the number of sampled units, for
#'   survey designs on the scale of the weights. The default is the number of rows or
#'   the sum of the weights.
#' @param start List with \code{beta}, a named vector of starting values of the response
#'   coefficients. Those not given start at 0.
#'
#' @return An object for the argument \code{method} of \code{\link{nmar}}.
#' @references
#' Qin, J., Leung, D., and Shao, J. (2002). Estimation with survey data under
#' nonignorable nonresponse or informative sampling. Journal of the American Statistical
#' Association, 97(457), 193-200. \doi{10.1198/016214502753479338}
#'
#' Chen, J., and Sitter, R. R. (1999). A pseudo empirical likelihood approach for
#' the effective use of auxiliary information in complex surveys. Statistica Sinica,
#' 9, 385-406.
#'
#' Wu, C. (2005). Algorithms and R codes for the pseudo empirical likelihood method
#' in survey sampling. Survey Methodology, 31(2), 239-243.
#' @seealso \code{\link{method_calib}}, \code{\link{method_exptilt}},
#'   \code{\link{method_selection}}
#' @examples
#' set.seed(1)
#' x1 <- rnorm(1000)
#' x2 <- rnorm(1000)
#' x3 <- rnorm(1000)
#' y <- 1 + x1 + x2 + x3 + rnorm(1000)
#' y[runif(1000) > plogis(1.5 - 0.5 * y)] <- NA
#' d <- data.frame(y, x1, x2, x3)
#' fit <- nmar(y ~ x1 + x2 + x3 | x1, d, method = method_el())
#' summary(fit)
#'
#' # Known population means
#' nmar(y ~ x1 + x2 + x3 | x1, d,
#'      method = method_el(auxiliary_means = c(x1 = 0, x2 = 0, x3 = 0)))
#'
#' if (requireNamespace("survey", quietly = TRUE)) {
#'   des <- survey::svydesign(ids = ~1, weights = rep(50, 1000), data = d)
#'   nmar(y ~ x1 + x2 + x3 | x1, des, method = method_el())
#' }
#' @keywords engine
#' @export
method_el <- function(
    standardize = TRUE,
    trim_cap = Inf,
    on_failure = c("return", "error"),
    variance_method = c("linearization", "bootstrap", "none"),
    bootstrap_reps = 500,
    auxiliary_means = NULL,
    control = list(),
    strata_augmentation = TRUE,
    n_total = NULL,
    start = NULL,
    family = c("logit", "probit", "cloglog")) {
  on_failure <- match.arg(on_failure)
  if (is.null(variance_method)) variance_method <- "none"
  variance_method <- match.arg(variance_method)
  if (is.character(family)) family <- match.arg(family)
  if (is.character(family)) {
    family <- switch(family,
      logit = logit_family(),
      probit = probit_family(),
      cloglog = cloglog_family()
    )
  }

  auxiliary_means <- el_external_means(auxiliary_means)

  engine <- list(
    standardize = standardize,
    trim_cap = trim_cap,
    on_failure = on_failure,
    variance_method = variance_method,
    bootstrap_reps = bootstrap_reps,
    auxiliary_means = auxiliary_means,
    control = control,
    strata_augmentation = strata_augmentation,
    n_total = n_total,
    start = start,
    family = family
  )
  validate_nmar_engine_el(engine)
  k <- intersect(names(control), names(formals(ps_control)))
  engine$control[k] <- el_control(control)[k]
  new_nmar_engine_el(engine)
}

# Means of another survey become a named vector with their covariance matrix as an
# attribute; el_model_input() adds it to the variance.
el_external_means <- function(x) {
  if (inherits(x, "svystat")) x <- nmar_totals(stats::coef(x), stats::vcov(x), "external")
  if (!inherits(x, "nmar_totals")) return(x)
  structure(x$total, vcov = x$vcov)
}

#' Construct EL Engine Object
#' @keywords internal
new_nmar_engine_el <- function(engine) {
  stopifnot(is.list(engine))
  class(engine) <- c("nmar_engine_el", "nmar_engine")
  engine
}

#' Validate EL Engine Settings
#' @keywords internal
validate_nmar_engine_el <- function(engine) {
  validator_assert_list(engine, name = "engine")
  validator_assert_logical(engine$standardize, name = "standardize")

  validator_assert_positive_number(engine$trim_cap, name = "trim_cap", allow_infinite = TRUE)
  validator_assert_positive_integer(engine$bootstrap_reps, name = "bootstrap_reps", is.finite = TRUE)
  validator_assert_choice(engine$on_failure, choices = c("return", "error"), name = "on_failure")
  validator_assert_choice(engine$variance_method, choices = c("linearization", "bootstrap", "none"), name = "variance_method")

  validator_assert_named_numeric(engine$auxiliary_means, name = "auxiliary_means", allow_null = TRUE)
  bad <- !is.finite(engine$auxiliary_means)
  if (any(bad)) {
    stop("`auxiliary_means` must be finite: ",
         paste(names(engine$auxiliary_means)[bad], collapse = ", "), ".", call. = FALSE)
  }
  validator_assert_list(engine$control, name = "control")
  old <- setdiff(names(engine$control), names(formals(ps_control)))
  if (length(old)) {
    warning("Ignored `control` parameters: ", paste(old, collapse = ", "),
            ". The solver has `maxit` and `tol`.", call. = FALSE)
  }
  validator_assert_logical(engine$strata_augmentation, name = "strata_augmentation")

  if (!is.null(engine$start) && (!is.list(engine$start) || is.null(names(engine$start)))) {
    stop("`start` must be a list with `beta`, a named vector: start = list(beta = c(y = 0.1)).",
         call. = FALSE)
  }
  if (!is.null(engine$n_total)) validator_assert_positive_number(engine$n_total, name = "n_total", allow_infinite = FALSE)

  fam <- engine$family
  if (!is.list(fam) || is.null(fam$name) || !is.function(fam$linkinv) || !is.function(fam$mu.eta) || !is.function(fam$score_eta)) {
    stop("family must be 'logit', 'probit', 'cloglog' or a valid family object with linkinv, mu.eta, score_eta")
  }

  engine
}
