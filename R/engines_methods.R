# Engines for the methods of fit.R -----------------------------------------
#
# nmar(y ~ a | b, data, engine): y is NA for nonrespondents, b holds the response
# covariates besides y, a the others. Each engine stores `method`, the arguments of
# nmar_fit() in `args` and the options of the method in `options`. method_multibc() and
# method_multirobust() take lists of models: there the formula is y ~ a, a the
# calibration variables.

.method_engine <- function(method, args = list(), options = list(), control = list()) {
  if (!is.list(control) || (length(control) && is.null(names(control)))) {
    stop("`control` must be a named list.", call. = FALSE)
  }
  bad <- setdiff(names(control), names(formals(ps_control)))
  if (length(bad)) stop("Unknown control parameters: ", paste(bad, collapse = ", "),
                        ".", call. = FALSE)
  args$variance <- if (!is.null(args$variance)) {
    match.arg(args$variance, c("finite", "superpopulation"))
  }
  structure(list(method = method, args = args, options = options,
                 control = do.call(ps_control, control),
                 variance_method = if (method %in% .boot_methods) "bootstrap" else
                   "linearization"),
            class = c(paste0("nmar_engine_", method), "nmar_engine_method", "nmar_engine"))
}

.links <- c("logit", "probit", "cloglog")

# Methods for independent units with bootstrap standard errors. Their weights are not
# inverse response probabilities.
.boot_methods <- c("multibc", "multirobust")

.check_flag <- function(v, name) {
  if (!is.logical(v) || length(v) != 1L || is.na(v)) {
    stop("`", name, "` must be TRUE or FALSE.", call. = FALSE)
  }
  v
}

.check_reps <- function(B) {
  if (!is.numeric(B) || length(B) != 1L || !is.finite(B) || B < 0 || B != round(B)) {
    stop("`bootstrap_reps` must be a non-negative whole number.", call. = FALSE)
  }
  as.integer(B)
}

#' Calibration weighting
#'
#' Estimates the response model by calibration: respondents weighted by the inverse
#' of their response probability must reproduce known totals (Chang and Kott, 2008).
#' No model for the outcome is needed. Use it with \code{\link{nmar}}.
#'
#' @details
#' \strong{Formula:} \code{y ~ a | b}. The response probability depends on \code{y},
#' which is \code{NA} for nonrespondents, and on the covariates \code{b}. Totals of
#' all covariates in \code{a} and \code{b} and the population size are reproduced.
#' At least one covariate must stand only left of \code{|} (instrument). An instrument
#' can also be categorical or a nonlinear term, see Identification in
#' \code{\link{method_exptilt}}.
#'
#' \strong{Assumptions:}
#' \itemize{
#' \item The response model is correct, including the link.
#' \item Instruments are related to \code{y}, but do not affect response given
#' \code{y} and \code{b}.
#' }
#' There is no protection against a wrong response model. A calibration without a
#' solution is a warning that the model does not fit. Choose covariates that predict
#' \code{y} among respondents, and not many in small samples: with 300 units and 11
#' totals, 95\% intervals covered the true mean in 84--87\% of simulated samples.
#'
#' \strong{Several solutions:} the equations can have more than one, mostly with a
#' skewed outcome. The one found from response at random is used, with a warning.
#'
#' \strong{More totals than parameters:} two versions are available. \code{"gmm"}
#' (Chang and Kott, 2008) has the same or smaller mean squared error in simulations.
#' \code{"regression"} (Kott and Liao, 2017, eq. 11) has less bias, but often several
#' solutions if the outcome is skewed. Otherwise both are the same.
#'
#' Standard errors are analytic and include the estimation of the response model.
#' The mean is divided by the sum of the final weights (Hajek).
#'
#' @param link Link of the response model: \code{"logit"}, \code{"probit"} or
#'   \code{"cloglog"}.
#' @param totals Population totals as a named vector with the names of the model
#'   matrix; \code{"(Intercept)"} is the population size. By default they are
#'   estimated from the sample, which needs the covariates of nonrespondents. They can
#'   also come from another survey, see \code{\link{nmar_totals}}.
#' @param reduce Version for more totals than parameters, see Details.
#' @param variance For data frames: \code{"superpopulation"} (default) or
#'   \code{"finite"}. Survey designs use the design.
#' @param control List with any of \code{maxit} (iterations, default 100), \code{tol}
#'   (tolerance, default 1e-10, at most 1e-8) and \code{n_gh}, \code{n_gl} (points of the
#'   numerical integration).
#' @return An object for the argument \code{method} of \code{\link{nmar}}.
#' @references
#' Chang, T., and Kott, P. S. (2008). Using calibration weighting to adjust for
#' nonresponse under a plausible model. Biometrika, 95(3), 555--571.
#' \doi{10.1093/biomet/asn022}
#'
#' Kott, P. S., and Liao, D. (2017). Calibration weighting for nonresponse that is not
#' missing at random. Journal of Survey Statistics and Methodology, 5(2), 159--174.
#' \doi{10.1093/jssam/smx003}
#' @seealso \code{\link{method_exptilt}}, \code{\link{method_selection}},
#'   \code{\link{method_multibc}}, \code{\link{method_el}},
#'   \code{\link{method_exptilt_categorical}} for categorical outcomes
#'
#' Tools for the result: \code{\link{nmar_diagnostics}}, \code{\link{nmar_weak_ci}},
#' \code{\link{nmar_sensitivity}}, \code{\link{nmar_bias}}, \code{\link{nmar_replicate}}
#' @examples
#' set.seed(1)
#' x1 <- rnorm(1000)
#' x2 <- rnorm(1000)
#' y <- 1 + x1 + x2 + rnorm(1000)
#' y[runif(1000) > plogis(1.5 - 0.5 * y)] <- NA
#' fit <- nmar(y ~ x1 + x2 | x2, data.frame(y, x1, x2), method = method_calib())
#' fit
#' @keywords engine
#' @export
method_calib <- function(link = c("logit", "probit", "cloglog"), totals = NULL,
                         reduce = c("gmm", "regression"), variance = NULL,
                         control = list()) {
  .method_engine("calib", list(link = match.arg(link), totals = totals,
                               variance = variance),
                 list(reduce = match.arg(reduce)), control)
}

#' Exponential tilting
#'
#' Combines a response model with a model for the outcome among respondents. Two
#' versions are available: the efficient score of Morikawa and Kim (2021) and the
#' mean-score equations of Riddles, Kim and Im (2016). Use it with
#' \code{\link{nmar}}.
#'
#' @details
#' \strong{Formula:} \code{y ~ a | b}. The response probability depends on \code{y},
#' which is \code{NA} for nonrespondents, and on the covariates \code{b}. The
#' outcome model contains \code{a} and \code{b}. At least one covariate must stand
#' only left of \code{|} (instrument), except with \code{identification = "model"}. All
#' covariates must be observed for nonrespondents.
#'
#' \strong{Which score.} Both use the same two models but differ in what they need
#' the outcome model for:
#' \describe{
#' \item{\code{"riddles"}}{replaces the unknown values of nonrespondents by their
#' expectation under the outcome model, tilted by the response model. If the
#' outcome model is wrong, so are these values, the response coefficients and the
#' mean, however large the sample is.}
#' \item{\code{"morikawa"}}{solves \eqn{\sum (1 - R_i / p_i) g(x_i) = 0}. If the
#' response model is correct, \eqn{1 - R_i / p_i} has mean zero for any function
#' \eqn{g}. The outcome model only serves to choose a good \eqn{g}: a wrong one
#' costs precision, but causes no bias. Available for a normal outcome
#' model with a logit link.}
#' }
#' \code{"auto"} uses \code{"morikawa"} where it is available and \code{"riddles"}
#' otherwise. Simulated bias of the mean and coverage of 95\% intervals (400 samples,
#' n = 2000, normal outcome model):
#' \tabular{lrrrr}{
#' Errors of respondents \tab riddles: bias \tab coverage \tab morikawa: bias \tab coverage \cr
#' normal       \tab  0.002 \tab 94\% \tab 0.002 \tab 95\% \cr
#' right-skewed \tab -0.037 \tab 78\% \tab 0.003 \tab 97\% \cr
#' left-skewed  \tab  0.067 \tab 60\% \tab 0.001 \tab 93\%
#' }
#' In small samples \code{"riddles"} can still have the smaller error: with
#' right-skewed errors and n = 500 its root mean squared error was 0.080 against
#' 0.098. \code{"morikawa"} had no solution in 1\% of these samples.
#'
#' \strong{Assumptions:}
#' \itemize{
#' \item The response model is correct. Neither score protects against a wrong one.
#' \item Instruments are related to \code{y}, but do not affect response given
#' \code{y} and \code{b}.
#' \item For \code{"riddles"}, the model of the outcome among respondents is correct.
#' }
#'
#' \strong{Identification.} Without an instrument the data do not show how \code{y}
#' affects response. The instrument can be:
#' \itemize{
#' \item A covariate that is related to \code{y}, but does not affect response given
#' \code{y} and \code{b}. It can be categorical, also with only two categories (Beppu
#' and Morikawa, 2024). With a binary instrument that shifts the mean of a normal
#' \code{y} (standard deviation 0.7) by 1, 0.5 or 0.1, the equations had no solution in
#' 0\%, 1\% and 27\% of simulated samples of 500 units.
#' \item A nonlinear term of the covariates in \code{b}, if the mean of \code{y} is not
#' linear in them (Morikawa and Kim, 2021): \code{y ~ x1 * x2 | x1 + x2} or
#' \code{y ~ splines::ns(x1, 4) | x1}. No other covariate is needed, but the result
#' then rests on the form of the response model: the nonlinear term must not affect
#' response. If it is the only instrument, the data cannot show whether this is true.
#' }
#' Simulations for \code{y ~ x1 * x2 | x1 + x2} (100 to 150 samples, n = 2000, normal
#' errors with standard deviation 0.5; the bias of the respondents' mean was -0.06 to
#' -0.10):
#' \tabular{rrrrr}{
#' x1:x2 in the mean of y \tab in the log odds of response \tab no solution \tab bias \tab coverage of 95\% intervals \cr
#' 0.6 \tab  0   \tab  0\% \tab  0.002 \tab 93\% \cr
#' 0.3 \tab  0   \tab  0\% \tab  0.003 \tab 95\% \cr
#' 0   \tab  0   \tab 41\% \tab -0.059 \tab 81\% \cr
#' 0.6 \tab -0.2 \tab  0\% \tab  0.027 \tab 75\%
#' }
#' \code{\link{nmar_diagnostics}} measures the strength of the instruments,
#' \code{\link{nmar_sensitivity}} shows the effect of an instrument that affects
#' response directly.
#'
#' \strong{Without an instrument,} \code{identification = "model"}: the same covariates can
#' stand on both sides of \code{|}, as in \code{y ~ x | x}. The form of the two models then
#' identifies the effect of \code{y} on response (Beppu, Choi, Morikawa and Im, 2026). This
#' works if the expected outcome of respondents is not a linear function of the covariates in
#' \code{b}, for example for counts with a log link or for a binary outcome, with a continuous
#' covariate. It never works for a normal outcome with a linear mean, nor for categorical
#' covariates with all their interactions. These models are errors.
#'
#' \code{gamma} maximises the likelihood of the response indicators given the covariates, for the
#' outcome model fitted to the respondents. The mean uses expected values of \code{y} for
#' nonrespondents. \code{score} is not used. Beppu et al. solve the mean-score equations of
#' Riddles, Kim and Im (2016) instead. With correct models both were equally accurate in
#' simulations (546 samples of 1000 units). They differed if the family of the outcome was right
#' for the population, but only approximately for respondents (1500 units, true mean 2.15, mean of
#' respondents 1.44 to 1.51). For counts (46 samples) the median estimate was 2.21 with the
#' likelihood and 2.84 with the mean-score equations. For a gamma outcome (59 samples) the
#' mean-score equations had a solution in 41\% of the samples, always below the mean of respondents.
#' The likelihood had a maximum in 32\%, with a median estimate of 1.96.
#'
#' Use it with care:
#' \itemize{
#' \item Both models must be correct, also where the data cannot show it. Any nonlinear effect of
#' the covariates on response is taken for an effect of \code{y}. Example: counts, 2000 units,
#' log mean linear in \code{x}, 107 and 215 samples. The bias was -0.003 with correct models, but
#' -0.12 if a small term, 0.1 times the square of \code{x}, was left out of the response model. With
#' response at random it was 0.11, for the mean of respondents 0.26.
#' \item Choose the outcome model by its fit to the respondents, for example with
#' \code{AIC(glm(y ~ x, family, data))}, and compare several plausible ones.
#' \item Identification is often weak. F measures how much of the expected outcome is not linear in
#' the covariates of the response model. If it is below 30, there is a warning. If the likelihood
#' has no maximum, the estimate is \code{NA}. \code{\link{nmar_weak_ci}} gives confidence
#' intervals that are valid for any strength, also without an estimate.
#' \item \code{\link{nmar_index}} needs neither an instrument nor such a form of the models. It
#' shows the mean for given strengths of the dependence.
#' }
#' Coverage of 95\% intervals of the mean for correct models, with the number of samples (count,
#' gamma, exponential and binary outcomes, 500 to 2000 units):
#' \tabular{lrr}{
#' F \tab usual interval \tab \code{nmar_weak_ci()} \cr
#' no maximum \tab none \tab 97\% (108) \cr
#' below 10 \tab 93\% (1442) \tab 99\% (822) \cr
#' 10 to 30 \tab 93\% (606) \tab 99\% (345) \cr
#' above 30 \tab 91\% (871) \tab 99\% (595)
#' }
#' For binary outcomes the usual interval covered the mean in 88 to 90\% only.
#'
#' \strong{Expectations of nonrespondents} for \code{"riddles"}:
#' \describe{
#' \item{\code{"quadrature"}}{integrals over the outcome model.}
#' \item{\code{"fractional"}}{weighted means over the outcomes of respondents, as in the
#' paper. The outcome model gives only the fractional weights. The reported mean is the mean of
#' respondents weighted by the inverse response probabilities. The paper has no survey weights;
#' they are an addition of this package. The fractional weight of a respondent's outcome is
#' proportional to the survey weight of this respondent, and the sums over respondents in its
#' denominator are weighted too.}
#' }
#' The default is \code{"fractional"} for the families \code{"lognormal"} and
#' \code{"exponential"} and \code{"quadrature"} otherwise. For skewed outcomes the integral
#' may not exist: for a log-normal outcome whenever response falls with the outcome. The
#' estimates with \code{"quadrature"} are then \code{NA}.
#'
#' \strong{Large samples.} With \code{"fractional"} every nonrespondent needs sums over all
#' respondents. If the numbers of nonrespondents and of distinct outcomes multiply to more
#' than one million, and in bootstrap samples, the outcomes are replaced by a grid of points.
#' This approximation is an addition of this package and not part of Riddles, Kim and Im
#' (2016). Every outcome is shared between its four nearest points by cubic interpolation,
#' which keeps the total weight and the first three moments. For a normal outcome the step is
#' 1/15 of the residual standard deviation of the outcome model; for skewed outcomes the points
#' are denser at small values. In 144 simulated samples of 3000 units this changed the mean by
#' at most 0.00002 standard deviations of the outcome. The interpolation is not accurate for
#' nonrespondents very far from the outcomes of respondents (about 20 residual standard
#' deviations). The method checks this at the solution and then uses a finer grid or all
#' outcomes. \code{diagnostics$grid_points} of the result has the number of points. Formulas:
#' \code{vignette("exptilt_theory", package = "NMAR")}.
#'
#' \strong{Standard errors} are analytic and include the estimation of both models. For
#' \code{"fractional"} they come from a bootstrap of the whole estimation. For survey designs it
#' uses the replicate weights of the package \pkg{svrep}. Means are divided by the sum of the
#' weights.
#'
#' \strong{Weights.} With \code{"quadrature"} the reported mean uses expected values of \code{y} for
#' nonrespondents. \code{weights()} gives the sampling weights divided by the response
#' probabilities, for other statistics. The mean of \code{y} with these weights is also
#' consistent, but not the same number: in one sample of 600 units 1.03 against the
#' reported 1.04, with a standard error of 0.08.
#'
#' @inheritParams method_calib
#' @param score \code{"auto"}, \code{"morikawa"} or \code{"riddles"}, see Details.
#' @param family Family of the outcome model, e.g. \code{gaussian()},
#'   \code{binomial()}, \code{poisson()}, \code{Gamma("log")}, \code{"lognormal"} (a normal
#'   model for \code{log(y)}; the reported mean is that of \code{y}), \code{"exponential"} (log
#'   link) or one made by \code{\link{nmar_family}}.
#'   For a Gamma outcome with strong skewness (shape about 1 or less) the coefficient of the
#'   outcome in the response model is often poorly determined and confidence intervals
#'   are too short.
#' @param expectation \code{"auto"}, \code{"quadrature"} or \code{"fractional"}: how the
#'   expectations of nonrespondents are computed, see Details.
#' @param exact For \code{"fractional"}: \code{TRUE} always uses the outcomes of all
#'   respondents instead of the grid. This takes more time in large samples.
#' @param bootstrap_reps Number of bootstrap samples for the standard error, 0 for none.
#'   Default: 50 for \code{"fractional"}; otherwise 0, and the standard error is analytic.
#' @param informative Use the survey weights to fit the outcome model? Needed for
#'   \code{"riddles"} if the sampling probabilities depend on \code{y} given the
#'   covariates, and for bootstrap standard errors with weights. \code{"fractional"} always
#'   uses the weights.
#' @param identification \code{"instrument"}: at least one covariate must stand only left of
#'   \code{|}. \code{"model"}: no instrument is needed, the form of the models identifies the
#'   mean, see Details.
#' @return An object for the argument \code{method} of \code{\link{nmar}}.
#' @references
#' Beppu, K., Choi, J., Morikawa, K., and Im, J. (2026). Identifying enhanced generalized
#' linear model estimation with nonignorable missing outcomes. Journal of the Royal
#' Statistical Society Series A: Statistics in Society, 189(3), 1546--1568.
#' \doi{10.1093/jrsssa/qnaf129}
#'
#' Beppu, K., and Morikawa, K. (2024). Verifiable identification condition for
#' nonignorable nonresponse data with categorical instrumental variables. Statistical
#' Theory and Related Fields, 8(1), 40--50. \doi{10.1080/24754269.2023.2300407}
#'
#' Morikawa, K., and Kim, J. K. (2021). Semiparametric optimal estimation with
#' nonignorable nonresponse data. The Annals of Statistics, 49(5), 2991--3014.
#' \doi{10.1214/21-AOS2070}
#'
#' Riddles, M. K., Kim, J. K., and Im, J. (2016). A propensity-score-adjustment method
#' for nonignorable nonresponse. Journal of Survey Statistics and Methodology, 4(2),
#' 215--245. \doi{10.1093/jssam/smv047}
#' @seealso \code{\link{method_calib}}, \code{\link{method_selection}},
#'   \code{\link{method_semiparametric}}, \code{\link{method_exptilt_categorical}}
#'
#' Tools for the result: \code{\link{nmar_diagnostics}}, \code{\link{nmar_weak_ci}},
#' \code{\link{nmar_sensitivity}}, \code{\link{nmar_bias}}, \code{\link{nmar_gof}},
#' \code{\link{nmar_select}}, \code{\link{nmar_impute}}, \code{\link{nmar_replicate}},
#' \code{\link{nmar_boot}}
#' @examples
#' set.seed(1)
#' x1 <- rnorm(1000)
#' x2 <- rnorm(1000)
#' y <- 1 + x1 + x2 + rnorm(1000)
#' y[runif(1000) > plogis(1.5 - 0.5 * y)] <- NA
#' d <- data.frame(y, x1, x2)
#' nmar(y ~ x1 + x2 | x2, d, method = method_exptilt())
#' nmar(y ~ x1 + x2 | x2, d, method = method_exptilt(score = "riddles"))
#'
#' # a log-normal outcome: expectations over the outcomes of respondents, bootstrap
#' d$income <- exp(0.5 + 0.3 * x1 + 0.5 * x2 + rnorm(1000, sd = 0.4))
#' d$income[runif(1000) > plogis(1.5 - 0.4 * d$income)] <- NA
#' nmar(income ~ x1 + x2 | x2, d,
#'      method = method_exptilt(family = "lognormal", bootstrap_reps = 10))
#'
#' # the mean of y is not linear in x2: x2^2 as the instrument
#' d$y <- 1 + x2 + 0.8 * x2^2 + rnorm(1000)
#' d$y[runif(1000) > plogis(1.5 - 0.5 * d$y)] <- NA
#' nmar(y ~ poly(x2, 2) | x2, d, method = method_exptilt())
#'
#' # a count and no instrument: identified by the log link
#' d$visits <- rpois(1000, exp(0.5 + 0.8 * x1))
#' d$visits[runif(1000) > plogis(2 - 0.4 * d$visits)] <- NA
#' fit <- nmar(visits ~ x1 | x1, d,
#'             method = method_exptilt(family = poisson(), identification = "model"))
#' fit
#' nmar_weak_ci(fit)
#' @keywords engine
#' @export
method_exptilt <- function(score = c("auto", "morikawa", "riddles"),
                           link = c("logit", "probit", "cloglog"),
                           family = stats::gaussian(),
                           expectation = c("auto", "quadrature", "fractional"), exact = FALSE,
                           bootstrap_reps = NULL, informative = FALSE,
                           identification = c("instrument", "model"),
                           variance = NULL, control = list()) {
  score <- match.arg(score)
  expectation <- match.arg(expectation)
  identification <- match.arg(identification)
  if (identification == "model" && (score != "auto" || expectation == "fractional")) {
    stop("identification = \"model\" has its own equations: leave out `score` and ",
         "expectation = \"fractional\".", call. = FALSE)
  }
  if (expectation == "auto") {
    expectation <- if (identification != "model" && score != "morikawa" && is.character(family) &&
      family[1L] %in% c("lognormal", "exponential")) "fractional" else "quadrature"
  }
  frac <- expectation == "fractional"
  if (frac && score == "morikawa") {
    stop("expectation = \"fractional\" belongs to score = \"riddles\".", call. = FALSE)
  }
  exact <- .check_flag(exact, "exact")
  if (exact && !frac) {
    stop("`exact` is an option of expectation = \"fractional\".", call. = FALSE)
  }
  B <- if (is.null(bootstrap_reps)) { if (frac) 50L else 0L } else .check_reps(bootstrap_reps)
  if (B == 1L) stop("`bootstrap_reps` must be 0 or at least 2.", call. = FALSE)
  e <- .method_engine("exptilt", list(link = match.arg(link), family = family,
                                      variance = variance),
                      list(score = score, informative = .check_flag(informative, "informative"),
                           expectation = expectation, exact = exact, bootstrap_reps = B,
                           identification = identification), control)
  e$variance_method <- if (B) "bootstrap" else if (frac) "none" else "linearization"
  e
}

# Bootstrap standard error of the mean: the whole estimation for every sample, starting
# from the estimate `g` of gamma. For a design the replicate weights stand for the samples,
# so the weights must be in all equations.
.exptilt_boot <- function(engine, formula, data, g, mean) {
  B <- engine$options$bootstrap_reps
  engine$options$bootstrap_reps <- 0L
  engine$options$start <- unname(g)
  v <- if (.is_design(data)) NULL else is.na(eval(formula[[2L]], data, environment(formula)))
  tryCatch(bootstrap_variance(
    data, function(data, ...) run_engine(engine, formula, data, 0L), mean, bootstrap_reps = B,
    resample_guard = function(indices, data) length(unique(v[indices])) == 2L)$se,
    error = function(e) {
      warning("No bootstrap standard error: ", conditionMessage(e), call. = FALSE)
      NA_real_
    })
}

#' Semiparametric response model
#'
#' The response covariates affect response by an unknown function; only the effect of the
#' outcome has a given form (Kim and Yu, 2011; Shao and Wang, 2016). Use it with
#' \code{\link{nmar}} if the log odds of response may not be linear in the covariates, as the
#' other methods assume.
#'
#' @details
#' \strong{Formula:} \code{y ~ a | b}. The response model is
#' \deqn{\log\frac{P(R = 1 \mid y, a, b)}{P(R = 0 \mid y, a, b)} = g(b) + \gamma y}{
#' log{P(R = 1 | y, a, b) / P(R = 0 | y, a, b)} = g(b) + gamma * y}
#' with any function \eqn{g}. \strong{You do not specify} \eqn{g}: it is estimated from the
#' data, and you only choose its covariates, those right of \code{|}. For a function with a
#' form that you choose, use \code{\link{method_exptilt}} with, for example,
#' \code{poly(b, 2)} right of \code{|}. The outcome is numeric or 0/1. At least one covariate must
#' stand only left of \code{|} (instrument); functions of \code{b}, such as
#' \code{I(b^2)}, are no instruments here. All covariates must be observed for
#' nonrespondents.
#'
#' \strong{Covariates in} \code{b}: any number of categorical ones and at most two continuous
#' ones, written without splines or polynomials:
#' \tabular{ll}{
#' right of \code{|} \tab \eqn{g}{g} \cr
#' \code{1} \tab a constant \cr
#' \code{region} \tab one value for each region \cr
#' \code{x} \tab a curve \cr
#' \code{x + region} \tab a curve for each region \cr
#' \code{x1 + x2} \tab a surface, with the interaction
#' }
#' Every combination of categories with nonrespondents needs respondents, and with a
#' continuous covariate many of them.
#'
#' \strong{Estimation.} For each \eqn{\gamma}{gamma}, respondents and nonrespondents with
#' similar covariates are compared:
#' \deqn{g(b) = \log\frac{\sum_{R_i = 1} w_i K_i(b) \exp(-\gamma y_i)}{\sum_{R_i = 0} w_i K_i(b)}}{
#' g(b) = log{sum over respondents of w_i K_i(b) exp(-gamma y_i) /
#' sum over nonrespondents of w_i K_i(b)}}
#' with survey weights \eqn{w_i}. \eqn{K_i(b)} is 1 for units in the same category, times a
#' normal kernel for the ranks of the continuous covariates within the category.
#' \eqn{\gamma}{gamma} solves the equation of the efficient score (Shetty, Ma and Zhao, 2025).
#' It needs the distribution of \code{y} among respondents: a normal, for 0/1 outcomes a
#' logit model, linear in \code{a} and with any function of \code{b}. A wrong one costs
#' precision, but causes no bias (Uehara, Lee and Kim, 2023). The mean is
#' \deqn{\sum_i w_i \{R_i y_i / p_i + (1 - R_i / p_i) q_i\} / \sum_i w_i}{
#' sum w_i {R_i y_i / p_i + (1 - R_i / p_i) q_i} / sum w_i}
#' as in Uehara, Lee and Kim (2023), who take the expected \code{y} of nonrespondents as
#' \eqn{q}. Here \eqn{q} is the function of the covariates with the smallest variance if the
#' model of \code{y} is correct.
#'
#' \strong{Assumptions:}
#' \itemize{
#' \item The log odds of response are the sum of a function of \code{b} and a linear effect
#' of \code{y}: no interaction of \code{y} and \code{b}, and the logit link.
#' \item Instruments are related to \code{y} given \code{b}, but do not affect response given
#' \code{y} and \code{b}.
#' }
#'
#' \strong{Comparison with a linear response model.} Bias of the mean and coverage of 95\%
#' intervals in 400 simulated samples of 1000 units. The mean of \code{y} contains the
#' same \eqn{g}; the respondents' mean had a bias between -0.30 and -0.15. The other two
#' columns are \code{\link{method_exptilt}} with linear effects and with natural splines
#' without interactions (4 degrees of freedom, 3 for each of two covariates) on both sides of
#' \code{|}:
#' \tabular{lrrr}{
#' \eqn{g}{g} \tab semiparametric \tab linear \tab splines \cr
#' linear \tab 0.000, 94\% \tab 0.002, 95\% \tab 0.001, 95\% \cr
#' sine \tab -0.001, 95\% \tab 0.228, 20\% \tab 0.044, 91\% \cr
#' step \tab 0.004, 94\% \tab 0.092, 77\% \tab 0.030, 93\% \cr
#' product of two covariates \tab -0.007, 94\% \tab 0.268, 24\% \tab 0.202, 22\% \cr
#' slopes that differ by category \tab -0.003, 94\% \tab 0.243, 15\% \tab 0.216, 16\%
#' }
#' With a linear \eqn{g} the standard error is not larger than that of the linear model. If
#' \code{y} depends on \code{b} in another way than response, the linear model has little
#' bias as well.
#'
#' \strong{Other simulations} (150 to 400 samples each). Coverage was 92--97\% with 1000 and
#' 4000 units, also for skewed errors, 0/1 outcomes, 20 categories in \code{b} and
#' informative survey weights. With 150 clusters of 8 units the standard error was 6\% too
#' small and the coverage 91\%. In samples of 3000 households from \code{\link{hbsurvey}} (log
#' expenditure, \code{b} = income and type of household) the bias was -0.017, that of the
#' respondents' mean -0.124, and the coverage 95\%.
#'
#' \strong{Weak instruments} draw the estimate towards that of response at random. If the
#' instrument shifted \code{y} by 0.25 residual standard deviations for one of its own, the
#' bias was -0.034 and the coverage 95\% (1000 units); with 0.1 they were -0.155 and 90\%.
#'
#' \strong{Population totals.} The final weights reproduce the totals of the full sample
#' for the categories in \code{b}, and approximately for its continuous covariates, not for the
#' instruments. Known totals can be used in two ways:
#' \itemize{
#' \item Calibrate the design first: \code{survey::calibrate(design, ~ a + b, totals, calfun =
#' "raking")}. The standard error takes this into account. In 400 samples of 1500 units it
#' reduced the standard deviation of the mean from 0.054 to 0.042; coverage was 95\%.
#' \item If the covariates of nonrespondents are not known, but their totals are, use
#' \code{\link{method_calib}(totals = )}. For categories in \code{b} it has the same response
#' model: \code{y ~ a + region | region}.
#' }
#'
#' \strong{Several solutions:} the equation is searched for
#' \eqn{|\gamma| sd(y) < 5}{|gamma| sd(y) < 5}. If it has several solutions, the one nearest
#' to response at random is used, with a warning, and \code{diagnostics$roots} has all of
#' them.
#'
#' \strong{Result.} \code{coef()} has \eqn{\gamma}{gamma}. The estimated \eqn{g} of all units
#' is in \code{diagnostics$response_function}, for a plot; it is not reliable at the ends of a
#' continuous covariate, where there are few units. Standard errors are analytic,
#' also for survey designs, and include the estimation of the response model. Means are
#' divided by the sum of the weights. \code{weights()} gives the sampling weights divided by
#' the response probabilities, for other statistics; the mean of \code{y} with these weights
#' is slightly different from the reported one. The functions \code{nmar_diagnostics()},
#' \code{nmar_replicate()} and other tools for results do not support this method.
#'
#' @inheritParams method_calib
#' @param bandwidth Standard deviation of the normal kernel, as a share of the units in a
#'   combination of categories: above 0, at most 1. By default \eqn{0.12 n^{-1/5}}{0.12
#'   n^(-1/5)} for one continuous covariate and \eqn{0.2 n^{-1/6}}{0.2 n^(-1/6)} for two,
#'   \eqn{n} units, or more if this would leave fewer than about 8 respondents or
#'   nonrespondents under the kernel. The mean depends little on it: with
#'   half and twice the default the bias in the setting "sine" was -0.003 and 0.000, the
#'   coverage 96\%.
#' @return An object for the argument \code{method} of \code{\link{nmar}}.
#' @references
#' Kim, J. K., and Yu, C. L. (2011). A semiparametric estimation of mean functionals with
#' nonignorable missing data. Journal of the American Statistical Association, 106(493),
#' 157--165. \doi{10.1198/jasa.2011.tm10104}
#'
#' Shao, J., and Wang, L. (2016). Semiparametric inverse propensity weighting for
#' nonignorable missing data. Biometrika, 103(1), 175--187. \doi{10.1093/biomet/asv071}
#'
#' Shetty, S., Ma, Y., and Zhao, J. (2025). Robust estimation under a semiparametric
#' propensity model for nonignorable missing data. Electronic Journal of Statistics, 19(1),
#' 956--981. \doi{10.1214/25-EJS2355}
#'
#' Uehara, M., Lee, D., and Kim, J. K. (2023). Statistical inference with semiparametric
#' nonignorable nonresponse models. Scandinavian Journal of Statistics, 50(4), 1795--1817.
#' \doi{10.1111/sjos.12652}
#' @seealso \code{\link{method_exptilt}}, \code{\link{method_calib}}
#' @examples
#' set.seed(1)
#' n <- 1000
#' x1 <- rnorm(n)
#' x2 <- rnorm(n)
#' g <- 1 + 1.2 * sin(2 * x2)
#' y <- g + 0.8 * x1 + rnorm(n)
#' y[runif(n) > plogis(g - 0.5 * y)] <- NA
#' d <- data.frame(y, x1, x2, region = sample(c("a", "b"), n, TRUE))
#' fit <- nmar(y ~ x1 | x2, d, method = method_semiparametric())
#' fit
#'
#' # the estimated function (points) and the true one
#' r <- fit$diagnostics$response_function
#' plot(r$x2, r$g, xlab = "x2", ylab = "g(x2)")
#' curve(1 + 1.2 * sin(2 * x), add = TRUE, col = 2)
#'
#' # another function in each region
#' nmar(y ~ x1 | x2 + region, d, method = method_semiparametric())
#' @keywords engine
#' @export
method_semiparametric <- function(bandwidth = NULL, variance = NULL, control = list()) {
  if (!is.null(bandwidth)) {
    if (!is.numeric(bandwidth) || length(bandwidth) != 1L || !is.finite(bandwidth) ||
        bandwidth <= 0 || bandwidth > 1) {
      stop("`bandwidth` must be one number above 0 and at most 1.", call. = FALSE)
    }
  }
  .method_engine("semiparametric", list(link = "logit", variance = variance),
                 list(bandwidth = bandwidth), control)
}

#' Exponential tilting for categorical outcomes
#'
#' Estimates the shares of the categories of an outcome with two or more categories.
#' Combines a response model that contains the outcome with the distribution of the
#' categories among respondents (Riddles, Kim and Im, 2016). Use it with
#' \code{\link{nmar}}.
#'
#' @details
#' \strong{Formula:} \code{y ~ a | b}. The response probability depends on \code{y},
#' which is \code{NA} for nonrespondents, and on the covariates \code{b}. The
#' distribution of \code{y} among respondents depends on \code{a} and \code{b}. At
#' least one covariate must stand only left of \code{|} (instrument). All covariates
#' must be observed for nonrespondents.
#'
#' The outcome is a factor or character variable; other outcomes are converted to a
#' factor. Tables of counts must have one row per unit, see the examples.
#'
#' \strong{Outcome among respondents:}
#' \describe{
#' \item{\code{"cells"}}{the shares of the categories in every combination of the
#' covariate values, without a model. Combinations with nonrespondents need
#' respondents.}
#' \item{\code{"logit"}}{a multinomial logit model with the main effects of the
#' covariates.}
#' }
#' \code{"auto"} uses \code{"logit"} if any covariate is numeric and \code{"cells"}
#' otherwise.
#'
#' \strong{Assumptions:}
#' \itemize{
#' \item The response model is correct.
#' \item Instruments are related to \code{y}, but do not affect response given
#' \code{y} and \code{b}. The number of combinations of covariate values must be at
#' least the number of response parameters.
#' \item For \code{"logit"}, the model of the outcome among respondents is correct.
#' }
#'
#' \strong{Boundary solutions.} With weak instruments or few nonrespondents the
#' solution often has response probability 1 for a category: its coefficient is
#' \code{Inf}, and a warning is given. The share of this category is then the smallest
#' possible with these data: no nonrespondent belongs to it. Standard errors are
#' \code{NA}: at the bound the estimates are not approximately normal.
#'
#' \strong{Sample size.} The method needs large samples. In simulations with three
#' categories (four settings, 1500 units) the bias of a share was up to 0.03, against
#' 0.07 among respondents, and 21--55\% of the samples had a boundary solution, so no
#' standard errors. With 12,000 units the bias was below 0.005. In other simulations
#' (five settings, 1000 and 3000 units) the 95\% intervals of solutions that were not
#' at the boundary covered the true shares in 96--99\% of the samples: they are too
#' wide rather than too short.
#'
#' Standard errors are analytic and include the estimation of both models. Survey
#' weights enter all equations. Shares are divided by the sum of the weights.
#' Confidence intervals are computed on the logit scale, so they lie between 0 and 1.
#'
#' \strong{Weights.} The shares use expected values for nonrespondents. \code{weights()}
#' gives the sampling weights divided by the response probabilities, for other statistics.
#' Shares computed with these weights are slightly different.
#'
#' @inheritParams method_calib
#' @param outcome_model \code{"auto"}, \code{"cells"} or \code{"logit"}, see Details.
#' @param interactions If \code{TRUE}, the effect of the outcome on response differs
#'   between the values of \code{b}. With \code{outcome_model = "cells"} this is the fully
#'   nonparametric approach of Riddles, Kim and Im (2016, Appendix 2). It
#'   needs more categories of the instruments.
#' @return An object for the argument \code{method} of \code{\link{nmar}}. The fitted object has one estimate
#'   per category: \code{y_hat} and \code{se} are vectors, \code{vcov()} returns their
#'   covariance matrix.
#' @references
#' Riddles, M. K., Kim, J. K., and Im, J. (2016). A propensity-score-adjustment method
#' for nonignorable nonresponse. Journal of Survey Statistics and Methodology, 4(2),
#' 215--245. \doi{10.1093/jssam/smv047}
#' @seealso \code{\link{method_exptilt}} for numeric outcomes
#' @examples
#' # Exit poll: one row for each combination with the number of voters, NA for refusals
#' data(voting)
#' parties <- c("Voted_A", "Voted_B", "Other", "Refusal")
#' polls <- data.frame(
#'   voting[rep(1:8, 4), c("Gender", "Age_group")],
#'   vote = rep(c("A", "B", "Other", NA), each = 8),
#'   n = unlist(voting[parties])
#' )
#' head(polls)
#'
#' # We assume that response depends on the vote and gender, but not on age: age is the
#' # instrument. This is a choice, the data cannot prove it. Riddles, Kim and Im (2016) use
#' # gender as the instrument, vote ~ Gender | Age_group. All voters of B are estimated to
#' # respond, hence the warning.
#' fit <- nmar(vote ~ Age_group | Gender, polls, method = "exptilt_categorical", counts = n)
#' fit
#' confint(fit)
#' @keywords engine
#' @export
method_exptilt_categorical <- function(outcome_model = c("auto", "cells", "logit"),
                                       interactions = FALSE,
                                       link = c("logit", "probit", "cloglog"),
                                       variance = NULL, control = list()){
  .method_engine("exptilt_categorical",
                 list(link = match.arg(link), variance = variance),
                 list(outcome_model = match.arg(outcome_model),
                      interactions = .check_flag(interactions, "interactions")), control)
}

#' Selection models
#'
#' Combines a response model with a model for the outcome of the full sample, by
#' calibration (Pfeffermann and Sikov, 2011), by maximum likelihood, or as the
#' selection model of Heckman (1979). Use it with \code{\link{nmar}}.
#'
#' @details
#' \strong{Formula:} \code{y ~ a | b}. The response probability depends on \code{y},
#' which is \code{NA} for nonrespondents, and on the covariates \code{b}. The outcome
#' model contains \code{a} and \code{b}, for \code{"heckman"} only \code{a}. The covariate
#' on one side only (instrument) can be categorical or a nonlinear term, see
#' Identification in \code{\link{method_exptilt}}.
#'
#' \strong{Estimators:}
#' \describe{
#' \item{\code{"calibration"}}{reproduces the totals of \code{b} and of the outcome
#' model's prediction. The nonrespondents' covariates are not needed if \code{totals}
#' are given, and \code{\link{nmar_impute}} can impute them. Needs a covariate only left of
#' \code{|}.}
#' \item{\code{"likelihood"}}{maximises the likelihood of respondents and
#' nonrespondents, whose covariates are needed. Needs a covariate only left of
#' \code{|}.}
#' \item{\code{"heckman"}}{normal outcome with a probit link. Response depends on
#' the residual of the outcome model, not on \code{y} itself, so it is a different
#' model from \code{"likelihood"} unless all covariates of \code{a} are in \code{b}.
#' Needs a covariate only right of \code{|}.}
#' }
#'
#' \strong{Mean.} By default respondents are weighted by the inverse of their
#' response probability. With \code{imputation = TRUE} respondents keep their values
#' and nonrespondents get a prediction from the outcome model. Imputation relies more
#' on that model: with skewed errors (n = 2000, logit link) its intervals covered the
#' true mean in 38--51\% of simulated samples, those of the weighted mean in
#' 90--95\%. With normal errors both were equally precise.
#'
#' For \code{"heckman"} imputation is the default. With its probit link the inverse
#' response probabilities have heavy tails, and the weighted mean is imprecise with
#' standard errors that are too small: in data from Heckman's model (n = 1000,
#' correlation 0.5, 1000 samples) its standard deviation was 0.111, the mean standard
#' error 0.085 and the coverage of 95\% intervals 91\%; with imputation 0.070, 0.071
#' and 96\%.
#'
#' \strong{Assumptions:}
#' \itemize{
#' \item The response model is correct.
#' \item \code{"calibration"}: instruments do not affect response given \code{y} and
#' \code{b}. The weighted mean does not need a correct distribution of the outcome.
#' \item \code{"likelihood"} and \code{"heckman"}: the outcome model is correct,
#' including its distribution.
#' }
#'
#' @inheritParams method_calib
#' @param estimator \code{"calibration"}, \code{"likelihood"} or \code{"heckman"}.
#' @param imputation Mean with imputed values for nonrespondents? By default only for
#'   \code{estimator = "heckman"}. See Details.
#' @param link Link of the response model; always \code{"probit"} for
#'   \code{estimator = "heckman"}.
#' @param family Family of the outcome model, as in \code{\link{method_exptilt}}.
#' @param totals Population totals for \code{estimator = "calibration"}, see
#'   \code{\link{method_calib}}.
#' @param informative Use the survey weights to fit the outcome model? By default
#'   only for the likelihood estimators.
#' @return An object for the argument \code{method} of \code{\link{nmar}}.
#' @references
#' Pfeffermann, D., and Sikov, A. (2011). Imputation and estimation under nonignorable
#' nonresponse in household surveys with missing covariate information. Journal of
#' Official Statistics, 27(2), 181--209.
#'
#' Heckman, J. J. (1979). Sample selection bias as a specification error.
#' Econometrica, 47(1), 153--161. \doi{10.2307/1912352}
#' @seealso \code{\link{method_calib}}, \code{\link{method_exptilt}}
#'
#' Tools for the result: \code{\link{nmar_diagnostics}}, \code{\link{nmar_weak_ci}},
#' \code{\link{nmar_sensitivity}}, \code{\link{nmar_bias}}, \code{\link{nmar_gof}},
#' \code{\link{nmar_select}}, \code{\link{nmar_impute}}, \code{\link{nmar_replicate}},
#' \code{\link{nmar_boot}}
#' @examples
#' set.seed(1)
#' x1 <- rnorm(1000)
#' x2 <- rnorm(1000)
#' y <- 1 + x1 + x2 + rnorm(1000)
#' y[runif(1000) > plogis(1.5 - 0.5 * y)] <- NA
#' nmar(y ~ x1 + x2 | x2, data.frame(y, x1, x2), method = method_selection())
#' @keywords engine
#' @export
method_selection <- function(estimator = c("calibration", "likelihood", "heckman"),
                             imputation = estimator == "heckman",
                             link = c("logit", "probit", "cloglog"),
                             family = stats::gaussian(), totals = NULL,
                             informative = NULL, variance = NULL, control = list()) {
  estimator <- match.arg(estimator)
  if (estimator == "heckman") {
    if (!missing(link) && !identical(link, "probit")) {
      stop("estimator = \"heckman\" has a probit link.", call. = FALSE)
    }
    link <- "probit"
  }
  if (!is.null(totals) && estimator != "calibration") {
    stop("`totals` are for estimator = \"calibration\" only.", call. = FALSE)
  }
  opt <- list(estimator = estimator, imputation = .check_flag(imputation, "imputation"))
  if (!is.null(informative)) opt$informative <- .check_flag(informative, "informative")
  .method_engine("selection", list(link = match.arg(link, .links), family = family,
                                   totals = totals, variance = variance), opt, control)
}

#' Multiple bias calibration
#'
#' Empirical likelihood with several response models (Cho, Kim and Qiu, 2025). The
#' mean is consistent if one of them is correct. Use it with \code{\link{nmar}}.
#'
#' @details
#' \strong{Formula:} \code{y ~ a}, without \code{|}: \code{y} is \code{NA} for
#' nonrespondents and the weights reproduce the sample means of the covariates
#' \code{a}. All response models are in \code{response}. Those with \code{y} are
#' estimated by calibration to \code{a}, so \code{a} must have at least one covariate
#' that is not in them (instrument).
#'
#' \strong{Assumptions:}
#' \itemize{
#' \item Units are independent and identically distributed: survey designs are not
#' supported.
#' \item One of the response models is correct.
#' \item All response models have the correct mean response rate. This is achieved
#' with a normal outcome model for the full population, so the protection against
#' wrong response models holds as far as the outcome model is correct.
#' \item \code{validation} is a sample from the same population without nonresponse.
#' }
#' Standard errors come from a bootstrap of all steps. Use \code{set.seed()} to
#' reproduce them.
#'
#' @inheritParams method_calib
#' @param response List of response models, one-sided formulas such as
#'   \code{list(~ y + x1, ~ y + x2)}. The outcome is written as in the main formula; a
#'   model without it means response at random. Names of the list are used in results.
#' @param validation Data frame with the outcome and all covariates observed.
#' @param outcome One-sided formula with the covariates of the outcome model; by default
#'   those of the main formula.
#' @param link \code{"logit"}, \code{"probit"} or \code{"cloglog"}, or a vector with one
#'   link for each response model.
#' @param bootstrap_reps Number of bootstrap samples; 0 for no standard error.
#' @return An object for the argument \code{method} of \code{\link{nmar}}.
#' @references
#' Cho, S., Kim, J. K., and Qiu, Y. (2025). Multiple bias calibration for valid
#' statistical inference under nonignorable nonresponse. Biometrics, 81(2), ujaf044.
#' \doi{10.1093/biomtc/ujaf044}
#' @seealso \code{\link{method_multirobust}}, \code{\link{method_calib}},
#'   \code{\link{method_exptilt}}
#' @examples
#' set.seed(1)
#' sim <- function(n) {
#'   d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
#'   d$y <- 1 + d$x1 + d$x2 + rnorm(n)
#'   d
#' }
#' d <- sim(1000)
#' d$y[runif(1000) > plogis(1.5 - 0.5 * d$y)] <- NA
#' eng <- method_multibc(response = list(main = ~ y + x2, other = ~ y + x1, mar = ~ x1 + x2),
#'                   validation = sim(100), bootstrap_reps = 20)
#' nmar(y ~ x1 + x2, d, method = eng)
#' @keywords engine
#' @export
method_multibc <- function(response, validation, outcome = NULL, link = "logit",
                       bootstrap_reps = 200, control = list()) {
  if (missing(response)) {
    stop("`response` is needed: a list of response models, for example ",
         "list(~ y + x1, ~ y + x2).", call. = FALSE)
  }
  if (inherits(response, "formula")) response <- list(response)
  if (!is.list(response) || !length(response)) {
    stop("`response` must be a list of one-sided formulas.", call. = FALSE)
  }
  for (f in response) .check_one_sided(f, "Each element of `response`")
  .model_names(response)
  if (missing(validation) || !is.data.frame(validation)) {
    stop("`validation` must be a data frame without nonresponse.", call. = FALSE)
  }
  if (!is.null(outcome)) .check_one_sided(outcome, "`outcome`")
  link <- match.arg(link, .links, several.ok = TRUE)
  if (!length(link) %in% c(1L, length(response))) {
    stop("`link` must have one element, or one for each response model.", call. = FALSE)
  }
  .method_engine("multibc", list(), list(response = response, outcome = outcome, links = link,
                                     validation = validation,
                                     B = .check_reps(bootstrap_reps)), control)
}

.check_one_sided <- function(f, what) {
  if (!inherits(f, "formula") || length(f) != 2L) {
    stop(what, " must be a one-sided formula, for example ~ x.", call. = FALSE)
  }
}

#' Pair of models for multiply robust calibration
#'
#' A response model and an outcome model that belong together, for the list
#' \code{pairs} of \code{\link{method_multirobust}}.
#'
#' @param response One-sided formula of the response model, such as \code{~ y + x1}. The
#'   outcome is written as in the main formula. Without it, response is at random given
#'   the covariates of the outcome model.
#' @param outcome One-sided formula with the covariates of the model of \code{y} among
#'   respondents.
#' @param link,family Link of the response model and family of the outcome model, if
#'   they are not those of the method.
#' @param x A pair of models.
#' @param ... Unused.
#' @return An object of class \code{nmar_model_pair}.
#' @seealso \code{\link{method_multirobust}}
#' @examples
#' model_pair(response = ~ y + x2, outcome = ~ x1 + x2)
#' model_pair(~ y + x1, ~ x1, link = "probit", family = Gamma("log"))
#' @keywords engine
#' @export
model_pair <- function(response, outcome, link = NULL, family = NULL) {
  if (missing(response) || missing(outcome)) {
    stop("A pair needs both models: model_pair(response = ~ y + x1, outcome = ~ x1 + x2).",
         call. = FALSE)
  }
  .check_one_sided(response, "`response`")
  .check_one_sided(outcome, "`outcome`")
  if (!is.null(family)) .resp_family(family, 5L)                       # stops if unknown
  structure(list(response = response, outcome = outcome,
                 link = if (!is.null(link)) match.arg(link, .links),
                 family = family),
            class = "nmar_model_pair")
}

#' @rdname model_pair
#' @export
print.nmar_model_pair <- function(x, ...) {
  f <- function(m) paste(deparse(m[[2L]]), collapse = " ")
  cat("Response model: ", f(x$response), if (!is.null(x$link)) paste0(" (", x$link, ")"),
      "\nOutcome model: ", f(x$outcome),
      if (!is.null(x$family)) paste0(" (", .resp_family(x$family, 5L)$name, ")"), "\n", sep = "")
  invisible(x)
}

#' Multiply robust calibration
#'
#' Combines several pairs of an outcome model and a response model (Han, 2018). The
#' mean is consistent if both models of one pair are correct. Use it with
#' \code{\link{nmar}}.
#'
#' @details
#' \strong{Formula:} \code{y ~ a}, without \code{|}: \code{y} is \code{NA} for
#' nonrespondents and \code{a} are the calibration variables with which the response
#' models are estimated. All models are in \code{pairs}. Covariates must be observed for
#' nonrespondents.
#'
#' \strong{Method:} a pair determines the distribution of \code{y} for nonrespondents
#' and so a mean of \code{y}. Respondents get positive weights such that, for every
#' pair, the weighted mean of the outcome model's predictions equals this mean. The
#' estimate is the weighted mean of \code{y}. The order of the pairs does not matter.
#'
#' \strong{Assumptions:}
#' \itemize{
#' \item Units are independent and identically distributed: survey designs are not
#' supported.
#' \item Both models of one pair are correct. A correct response model does not help
#' if its outcome model is wrong; \code{\link{method_calib}} and the default of
#' \code{\link{method_exptilt}} need the response model only.
#' \item All response models are identified, also the wrong ones. Each needs an
#' instrument: a covariate related to \code{y} that is not in the model and does not
#' affect response given \code{y} and the model's covariates. They are estimated as
#' in \code{\link{method_calib}} with \code{reduce = "regression"}, by calibration to
#' the covariates of the formula and their own.
#' \item Weights as described above exist. The covariates must predict \code{y} well
#' enough, and the means of the pairs must not contradict each other.
#' }
#' If there is no solution, the estimate is \code{NA} with a warning.
#'
#' \strong{Choice of the pairs:} the outcome models must differ, so in practice at most
#' one of them is correct. Use few pairs, chosen with care: wrong pairs cost precision.
#' One respondent can get a large share of the weight, and then the estimate hardly
#' becomes more precise with more data. \code{print()} shows the largest share.
#' Simulated bias of the mean, standard deviation and coverage of 95\% intervals (500
#' samples, true mean 1.71):
#' \tabular{lrrrrrr}{
#' \tab n = 500: bias \tab SD \tab coverage \tab n = 2000: bias \tab SD \tab coverage \cr
#' one correct pair              \tab  0.00 \tab 0.09 \tab 96\% \tab  0.00 \tab 0.05 \tab 95\% \cr
#' one correct, one wrong pair   \tab -0.01 \tab 0.12 \tab 98\% \tab  0.00 \tab 0.06 \tab 96\% \cr
#' one correct, two wrong pairs  \tab  0.00 \tab 0.15 \tab 97\% \tab  0.01 \tab 0.10 \tab 91\% \cr
#' two pairs, both wrong         \tab -0.24 \tab 0.11 \tab 41\% \tab -0.24 \tab 0.05 \tab  0\% \cr
#' \code{method_calib()}, correct \tab -0.01 \tab 0.09 \tab 95\% \tab 0.00 \tab 0.05 \tab 96\%
#' }
#' In a second simulation a wrong pair next to the correct one made the standard
#' deviation 2--3 times larger, and with n = 500 there was no solution in 2--4\% of the
#' samples.
#'
#' The weights are made for the mean of \code{y}. Do not use them for other variables.
#' Standard errors come from a bootstrap of all steps, as in the paper. Use
#' \code{set.seed()} to reproduce them.
#'
#' @inheritParams method_calib
#' @param pairs List of pairs of models made with \code{\link{model_pair}}. Names of the
#'   list are used in results.
#' @param link,family Link of the response models and family of the outcome models, e.g.
#'   \code{gaussian()}, \code{binomial()}, \code{poisson()} or \code{Gamma("log")}. A
#'   pair can have its own.
#' @param bootstrap_reps Number of bootstrap samples; 0 for no standard error.
#' @return An object for the argument \code{method} of \code{\link{nmar}}.
#' @references
#' Han, P. (2018). Calibration and multiple robustness when data are missing not at
#' random. Statistica Sinica, 28(4), 1725--1740. \doi{10.5705/ss.202015.0408}
#' @seealso \code{\link{model_pair}}, \code{\link{method_multibc}},
#'   \code{\link{method_calib}}, \code{\link{method_exptilt}}
#' @examples
#' set.seed(1)
#' x1 <- rnorm(1000)
#' x2 <- rnorm(1000)
#' y <- 1 + x1 + x2 + rnorm(1000)
#' y[runif(1000) > plogis(1.5 - 0.5 * y)] <- NA
#' d <- data.frame(y, x1, x2)
#' eng <- method_multirobust(
#'   pairs = list(
#'     main = model_pair(response = ~ y + x2, outcome = ~ x1 + x2),
#'     simple = model_pair(response = ~ y + x1, outcome = ~ x1)
#'   ),
#'   bootstrap_reps = 20
#' )
#' nmar(y ~ x1 + x2, d, method = eng)
#' @keywords engine
#' @export
method_multirobust <- function(pairs, link = c("logit", "probit", "cloglog"),
                               family = stats::gaussian(), bootstrap_reps = 200,
                               control = list()) {
  is_pair <- function(p) inherits(p, "nmar_model_pair")
  if (!missing(pairs) && is_pair(pairs)) pairs <- list(pairs)
  if (missing(pairs) || !is.list(pairs) || !length(pairs) ||
      !all(vapply(pairs, is_pair, TRUE)) || is_pair(link)) {
    stop("`pairs` must be a list of pairs of models, for example\n",
         "  list(model_pair(response = ~ y + x2, outcome = ~ x1 + x2),\n",
         "       model_pair(response = ~ y + x1, outcome = ~ x1))", call. = FALSE)
  }
  .model_names(pairs)
  .method_engine("multirobust", list(link = match.arg(link), family = family),
                 list(pairs = pairs, B = .check_reps(bootstrap_reps)), control)
}

# ---- From nmar() to nmar_fit() -------------------------------------------

# Formulas of nmar_fit() for y ~ a, for the engines that take lists of models.
.list_formulas <- function(formula, engine, data) {
  name <- paste0("method_", engine$method, "()")
  opts <- engine$options
  y <- formula[[2L]]
  if (any(c("|", ".", "offset") %in% all.names(formula[[3L]]))) {
    stop("Write the formula as y ~ a, without `|`, `.` and offsets, for ", name,
         ": the response models are given in `", if (engine$method == "multibc") "response"
         else "pairs", "`.", call. = FALSE)
  }
  .check_intercept(formula[[3L]])
  models <- c(unname(opts$response), if (!is.null(opts$outcome)) list(opts$outcome),
              do.call(c, lapply(unname(opts$pairs), function(p) list(p$response, p$outcome))))
  if (any(all.vars(y) %in% c(all.vars(formula[[3L]]), all.vars(opts$outcome)))) {
    stop("The outcome is allowed in response models only, not among the covariates.",
         call. = FALSE)
  }
  v <- unique(unlist(lapply(c(list(formula), models), function(f) {
    .check_vars(f, names(data))
    all.vars(f)
  })))
  .check_numeric_outcome(eval(y, data, environment(formula)))
  v <- setdiff(intersect(v, names(data)), all.vars(y))
  na <- vapply(v, function(j) anyNA(data[[j]]), TRUE)
  if (any(na)) {
    stop(name, " needs the covariates of all units, also of nonrespondents; missing ",
         "values in ", paste(v[na], collapse = ", "), ".", call. = FALSE)
  }
  f <- function(lhs, rhs, env = environment(formula)) {
    o <- stats::as.formula(if (is.null(lhs)) call("~", rhs) else call("~", lhs, rhs))
    environment(o) <- env
    o
  }
  out <- list(formula = f(call("!", call("is.na", y)), y), mean = f(NULL, y),
              y = .dp(y), calib = f(NULL, formula[[3L]]))
  out$outcome <- if (engine$method == "multirobust") f(y, 1) else    # models in `pairs`
    if (is.null(opts$outcome)) f(y, formula[[3L]]) else
      f(y, opts$outcome[[2L]], environment(opts$outcome))
  out
}

# Variables of a formula must be columns of the data or objects that the formula sees,
# such as `pi` or a constant of the user. Functions do not count: a misspelt name that a
# function has too, such as `t`, is reported here and not by model.frame().
.check_vars <- function(f, cols) {
  v <- setdiff(all.vars(f), cols)
  env <- environment(f)
  if (is.null(env)) env <- globalenv()
  miss <- v[!vapply(v, function(n) {
    o <- get0(n, envir = env)
    !is.null(o) && !is.function(o)
  }, TRUE)]
  if (length(miss)) stop("Variables not found in `data`: ", paste(miss, collapse = ", "),
                         ".", call. = FALSE)
}

# `- 1`, `+ 0` and `| 0` were ignored: all models here need an intercept.
.check_intercept <- function(...) {
  for (e in list(...)) {
    if (!attr(stats::terms(stats::as.formula(call("~", e))), "intercept")) {
      stop("The models always have an intercept: remove `- 1` or `0` from the formula. ",
           "A response model without covariates is `| 1`.", call. = FALSE)
    }
  }
}

# The engines report one mean. A factor would give one column for each level.
.check_numeric_outcome <- function(v) {
  if (is.factor(v) || is.character(v)) {
    stop("The outcome is a factor or text; this method needs a numeric outcome. For the ",
         "shares of categories use method_exptilt_categorical().", call. = FALSE)
  }
  # a mean of dates or time differences would lose its unit
  if (!is.numeric(v) && !is.logical(v)) {
    stop("The outcome is of class ", class(v)[1L], "; this method needs a numeric outcome. ",
         "Convert it first, for example with as.numeric().", call. = FALSE)
  }
}

# Formulas of nmar_fit() for y ~ a | b.
.method_formulas <- function(formula, engine, data) {
  y <- formula[[2L]]
  rhs <- formula[[3L]]
  bar <- function(e) is.call(e) && identical(e[[1L]], as.name("|"))
  a <- if (bar(rhs)) rhs[[2L]] else rhs
  b <- if (bar(rhs)) rhs[[3L]] else 1
  if (any(c("|", ".", "offset") %in% c(all.names(a), all.names(b)))) {
    stop("Write the formula as y ~ a | b, with one `|` and without `.` and offsets.",
         call. = FALSE)
  }
  .check_vars(formula, if (.is_design(data)) names(data$variables) else names(data))
  .check_intercept(a, b)
  lab <- function(e) attr(stats::terms(stats::as.formula(call("~", e))), "term.labels")
  again <- function(l) if (length(l)) lab(stats::reformulate(l)[[2L]]) else l
  # names that the terms of `b` have in the response model, also for `a`: x2:x1 or x1:x2
  lb <- again(lab(b))
  la <- .match_terms(lab(a), lb)
  both <- union(la, lb)
  if (!all(lb %in% again(both))) both <- union(lb, la)
  cat <- engine$method == "exptilt_categorical"
  v <- eval(y, if (.is_design(data)) data$variables else data, environment(formula))
  if (cat) {
    if (length(unique(v[!is.na(v)])) < 2L) {
      stop("The outcome is constant among respondents.", call. = FALSE)
    }
    if (!is.factor(v) && !is.character(v)) y <- call("factor", y)
  } else {
    .check_numeric_outcome(v)
  }
  yn <- .dp(y)
  if (any(all.vars(y) %in% c(all.vars(a), all.vars(b)))) {
    stop("The outcome can stand right of `|` only on its own and as it is written on the ",
         "left side, for example ", yn, " ~ x1 + x2 | ", yn, " + x2. It is always in the ",
         "response model.", call. = FALSE)
  }
  heck <- identical(engine$options$estimator, "heckman")
  if (heck && !length(setdiff(lb, la))) {
    stop("not identified: Heckman's model needs a covariate only right of `|`.",
         call. = FALSE)
  }
  inst <- if (heck) setdiff(lb, la) else setdiff(la, lb)
  if (engine$method == "semiparametric") {       # functions of b are part of g(b)
    inst <- inst[!vapply(inst, function(l) all(all.vars(str2lang(l)) %in% all.vars(b)), TRUE)]
  }
  if (!length(inst) && !identical(engine$options$identification, "model")) {
    stop("not identified: at least one covariate must stand only left of `|` ",
         "(instrument).", if (engine$method == "exptilt")
           " See identification = \"model\" in ?method_exptilt for models without one.",
         call. = FALSE)
  }
  f <- function(lhs, l) {
    o <- stats::reformulate(c("1", l), lhs)
    environment(o) <- environment(formula)
    o
  }
  ly <- if (cat && engine$options$interactions && length(lb)) paste0(yn, ":", lb)
  out <- list(formula = f(call("!", call("is.na", formula[[2L]])), c(yn, lb, ly)),
              mean = f(NULL, yn), y = yn, b = lb,
              instruments = inst)
  m <- engine$method
  if (m == "calib" || identical(engine$options$estimator, "calibration")) {
    out$calib <- f(NULL, both)
  }
  if (m != "calib") out$outcome <- f(y, if (heck) la else both)
  if (cat) {
    x <- stats::model.frame(f(NULL, both), if (.is_design(data)) data$variables else
      data, na.action = stats::na.pass)
    out$cells <- !any(vapply(x, is.numeric, TRUE))
  }
  out
}

#' @exportS3Method run_engine nmar_engine_method
run_engine.nmar_engine_method <- function(engine, formula, data, trace_level = 0) {
  svy <- .is_design(data)
  boot <- engine$method %in% .boot_methods
  if (boot && svy) {
    stop("method_", engine$method, "() does not support survey designs or weights.",
         call. = FALSE)
  }
  fs <- if (boot) .list_formulas(formula, engine, data) else
    .method_formulas(formula, engine, data)
  cat <- engine$method == "exptilt_categorical"
  opts <- engine$options
  opts$outcome <- NULL                                  # it is in `fs`
  if (cat) {
    opts$interactions <- NULL
    if (opts$outcome_model == "auto") opts$outcome_model <- if (fs$cells) "cells" else "logit"
  }
  B <- if (engine$method == "exptilt") opts$bootstrap_reps else 0L
  if (B && svy && !opts$informative && opts$expectation == "quadrature") {
    stop("Bootstrap standard errors with weights need informative = TRUE: the replicate weights ",
         "must enter the equations of both models. Without `bootstrap_reps` the standard error ",
         "is analytic.", call. = FALSE)
  }
  if (engine$method == "exptilt") opts$bootstrap_reps <- NULL
  say <- create_verboser(trace_level)
  v <- is.na(eval(formula[[2L]], if (svy) data$variables else data, environment(formula)))
  if (!any(v) && is.null(engine$args$totals)) {
    stop("There are no nonrespondents: the outcome has no missing values.",
         if (!is.null(fs$calib) && !boot) paste(" If the data contain the respondents only,",
                                                "give the population totals in `totals`."),
         call. = FALSE)
  }
  say(sprintf("%s: %d respondents of %d units", engine_name(engine), sum(!v), length(v)),
      level = 1, type = "step")
  fit <- do.call(nmar_fit, c(
    list(formula = fs$formula, data = data, calib = fs$calib, outcome = fs$outcome,
         method = engine$method, control = engine$control),
    engine$args[!vapply(engine$args, is.null, TRUE)], opts))
  .trace_fit(say, fit)
  if (boot && fit$converged) {
    say(sprintf("Standard error: %d bootstrap samples", fit$B), level = 1, type = "step")
  }
  m <- if (cat) .cat_estimates(fit) else as.list(fit_mean(fit, fs$mean)[1L, ])
  if (B && fit$converged) {
    say(sprintf("Standard error: %d bootstrap samples", B), level = 1, type = "step")
    m$se <- .exptilt_boot(engine, formula, data, fit$xi[.idx_gamma(fit$d)], m$mean)
  }
  x <- fit$input
  wr <- x$w[x$R]
  sw <- if (anyNA(x$w)) NA_real_ else sum(x$w)
  y <- eval(formula[[2L]], x$data, environment(formula))[x$R]
  opt <- fit$options$score %||% fit$options$outcome_model %||% fit$estimator
  rm <- if (cat) colSums(wr * outer(fit$input$y, fit$levels, `==`)) / sum(wr) else
    stats::weighted.mean(as.numeric(y), wr)
  fit$call <- NULL
  # for results: a name without backticks, a transformation as it is written
  name <- if (is.name(formula[[2L]])) as.character(formula[[2L]]) else .dp(formula[[2L]])
  say(paste0(if (cat) "Share of " else "Mean of ", if (cat) fit$levels else name, ": ",
             nmar_fmt_num(m$mean), " (se ", nmar_fmt_num(m$se), ")", collapse = ", "),
      level = 1, type = "result")
  new_nmar_result(
    estimate = m$mean, se = m$se, estimate_name = if (cat) fit$levels else name,
    estimate_vcov = m$vcov,
    converged = isTRUE(fit$converged),
    model = list(coefficients = fit$coefficients, vcov = fit$vcov),
    weights_info = list(values = if (fit$converged) fit$weights else numeric(0)),
    sample = list(n_total = x$N, n_respondents = sum(x$R), is_survey = svy,
                  design = if (svy) data, n = x$n, sum_weights = sw,
                  size_given = !"(Intercept)" %in% x$own),
    inference = list(variance_method = engine$variance_method, scale = if (cat) "logit",
                     df = if (is.null(x$des)) NA_real_ else .des_df(x$des)),
    diagnostics = list(respondents_mean = rm,
                       outcome = if (cat) name,
                       boundary = fit$boundary,
                       test = if (fit$converged && engine$method == "calib")
                         .calib_test(fit), roots = fit$roots,
                       label = fit$label, option = opt,
                       expectation = fit$options$expectation, grid_points = fit$grid_points,
                       y_mean = if (!is.null(fit$y_mean)) sub("^Y[123]: ", "", fit$y_mean),
                       models = fit$response, pairs = fit$pairs,
                       max_share = fit$max_share,
                       link = engine$args$link, instruments = fs$instruments,
                       curvature = fit$curvature,
                       smooth_terms = fit$smooth_terms, bandwidth = fit$bandwidth,
                       response_function = fit$g),
    meta = list(engine_name = engine_name(engine), formula = formula),
    extra = list(fit = fit, fitted_values = if (fit$converged &&
      !boot) wr / fit$weights),
    class = "nmar_result_method")
}

# Progress messages, `say` from create_verboser(). 1: solved or not; 2: response model
# and weights; 3: settings of the solver and totals.
.trace_fit <- function(say, fit) {
  num <- function(v) trimws(format(signif(unname(v), 4L)))
  if (!isTRUE(fit$converged)) {
    say("No solution", level = 1, type = "result")
  } else {
    it <- fit$iterations
    say(paste0("Solved", if (length(it)) paste(" after", it, "iterations"),
               if (NROW(fit$roots) > 1L) paste0(", ", NROW(fit$roots), " solutions")),
        level = 1, type = "result")
    b <- fit$coefficients
    say(paste0("Response coefficients: ", paste(names(b), num(b), collapse = ", ")),
        level = 2, type = "detail")
    a <- fit$weights
    say(paste0("Largest weight of a respondent: ", num(100 * max(a) / sum(a)),
               "% of the total"), level = 2, type = "detail")
  }
  o <- fit$control
  say(sprintf("Solver: maxit = %d, tol = %g", o$maxit, o$tol), level = 3, type = "detail")
  x <- fit$input
  if (!is.null(x$tot)) {
    say(paste0("Totals: ", paste(colnames(x$C), num(x$tot), collapse = ", ")),
        level = 3, type = "detail")
  }
}

#' @keywords engine_view
#' @export
engine_name.nmar_engine_method <- function(x) {
  switch(x$method, calib = "calibration", exptilt = "exponential_tilting", selection = "selection",
         exptilt_categorical = "exponential_tilting_categorical",
         multibc = "multiple_bias_calibration",
         multirobust = "multiply_robust_calibration", semiparametric = "semiparametric")
}

.method_label <- function(d) {
  opt <- c(auto = "", morikawa = "Morikawa-Kim score", riddles = "Riddles-Kim-Im score",
           calibration = "calibration", likelihood = "maximum likelihood",
           heckman = "Heckman", cells = "shares of respondents in cells",
           logit = "multinomial logit for respondents")
  if (!is.null(d$smooth_terms)) {
    opt[c("normal", "logit")] <- paste(c("normal", "logit"), "working model")
  }
  paste0(d$label, if (!is.null(d$option)) paste0(", ", opt[[d$option]]),
         if (identical(d$expectation, "fractional")) paste0(
           ", fractional weights", if (!is.null(d$grid_points)) paste0(
             " (", d$grid_points, " grid points)")))
}

# Terms of the response model for print methods; b: its coefficients
.response_terms <- function(b, d) {
  g <- d$smooth_terms
  if (is.null(g)) return(names(b)[-1L])
  c(names(b), if (length(g)) paste0("g(", paste(g, collapse = ", "), ")"))
}

.print_method <- function(x, s, d, y, est, se, ci, level = 0.95) {
  f <- nmar_fmt_num
  cat("NMAR Result\n------------\n")
  cat("Estimator: ", .method_label(d), "\n", sep = "")
  if (is.null(d$models) && is.null(d$pairs)) {
    cat("Response model: ", d$link, ", ", paste(x, collapse = " + "), "\n", sep = "")
  }
  if (length(d$instruments)) {
    cat("Instruments: ", paste(d$instruments, collapse = ", "), "\n", sep = "")
  }
  if (!is.null(d$curvature)) {
    cat("Identified by the form of the models, F = ", signif(d$curvature, 2L),
        " (see nmar_weak_ci())\n", sep = "")
  }
  cat("Respondents: ", s$n_respondents, " of ", s$n, "\n", sep = "")
  num <- function(v) format(v, big.mark = "", scientific = FALSE, digits = 10L)
  if (isTRUE(s$size_given)) {
    cat("Population size: ", num(s$n_total), " (given)",
        if (is.finite(s$sum_weights)) paste0(", sum of weights: ", num(s$sum_weights)),
        "\n", sep = "")
  } else if (isTRUE(s$is_survey)) {
    cat("Population size: ", num(s$n_total), " (sum of weights)\n", sep = "")
  }
  if (length(est) > 1L) {
    cat("Shares of ", d$outcome, ":\n", sep = "")
    tab <- cbind(Respondents = d$respondents_mean, Estimate = est, SE = se, ci)
    rownames(tab) <- y
    print(round(tab, nmar_get_digits()))
    if (!all(is.finite(est))) cat("The equations have no solution\n")
    if (length(d$boundary)) {
      cat("Boundary solution: response probability 1 for ",
          paste(d$boundary, collapse = ", "), "; no standard errors\n", sep = "")
    }
  } else {
    cat("Mean of respondents: ", f(d$respondents_mean), "\n", sep = "")
    if (!is.finite(est)) {
      cat("Mean of ", y, ": NA, ", d$message %||% "the equations have no solution", "\n",
          sep = "")
    } else {
      cat("Mean of ", y, ": ", f(est), if (is.finite(se)) paste0(" (se ", f(se), ", ",
          format(100 * level), "% CI: ", f(ci[1L]), ", ", f(ci[2L]), ")"), "\n", sep = "")
    }
  }
  if (!is.null(p <- d$models)) {
    cat("Response models:\n",
        paste0("  ", rownames(p), ": ", p$response, " (", p$link, ")\n"), sep = "")
  }
  if (!is.null(p <- d$pairs)) {
    ok <- is.finite(est)
    cat("Pairs of models", if (ok) " and the mean that each implies", ":\n",
        paste0("  ", rownames(p), ": response ", p$response, " (", p$link, "), outcome ",
               p$outcome, " (", p$family, ")", if (ok) paste0(": ", vapply(p$mean, f, "")),
               "\n"), sep = "")
    if (ok) cat("Largest weight of a respondent: ", format(100 * d$max_share, digits = 2),
                "% of the total\n", sep = "")
  }
  if (NROW(d$roots) > 1L) cat("The equations have several solutions, see ",
                              "`x$diagnostics$roots`\n", sep = "")
}

#' @keywords result_view
#' @export
print.nmar_result_method <- function(x, ...) {
  .print_method(.response_terms(x$model$coefficients, x$diagnostics), x$sample, x$diagnostics,
                x$estimate_name, x$y_hat, x$se, confint(x))
  invisible(x)
}

#' @keywords result_view
#' @export
summary.nmar_result_method <- function(object, conf.level = 0.95, ...) {
  out <- NextMethod()
  out$response_model <- object$model$coefficients
  out$response_vcov <- object$model$vcov
  out$df <- object$inference$df
  out$ci <- confint(object, level = conf.level)
  out$level <- conf.level
  out$sample <- object$sample
  out$diagnostics <- object$diagnostics
  class(out) <- c("summary_nmar_result_method", class(out))
  out
}

#' @keywords result_view
#' @export
print.summary_nmar_result_method <- function(x, ...) {
  .print_method(.response_terms(x$response_model, x$diagnostics), x$sample,
                x$diagnostics, x$estimate_name, x$y_hat, x$se, x$ci, x$level)
  if (all(is.finite(x$y_hat)) && length(x$response_model)) {
    n <- NROW(x$diagnostics$models) + NROW(x$diagnostics$pairs)
    cat("\nResponse model", if (n > 1L) "s", ":\n", sep = "")
    tab <- coef(x)
    names(tab)[1L] <- "Estimate"
    if (all(is.na(tab[[2L]]))) tab <- tab[1L]           # no standard errors
    print(round(tab, nmar_get_digits()))
    j <- x$diagnostics$test
    if (isTRUE(is.finite(j$J))) {
      cat("\nTest of the extra totals: J = ", nmar_fmt_num(j$J, 3L), ", df = ", j$df,
          ", p = ", format.pval(j$p.value, 3L), "\n", sep = "")
    }
  }
  invisible(x)
}
