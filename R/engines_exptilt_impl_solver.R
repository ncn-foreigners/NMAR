#' Largest score, relative to the sum of weights, still taken as solved
#' @keywords internal
#' @noRd
ET_MAX_THRESHOLD <- 1e-4

#' Check the tolerance for the score
#'
#' The score is divided by the sum of weights, so at the starting value it is
#' often below 0.1. A loose tolerance would return the respondents' mean as a
#' solution.
#'
#' @keywords internal
#' @noRd
et_check_threshold <- function(stopping_threshold) {
  if (stopping_threshold > ET_MAX_THRESHOLD) {
    warning(sprintf(
      "`stopping_threshold` now refers to the score divided by the sum of weights; %g was reduced to %g.",
      stopping_threshold, ET_MAX_THRESHOLD
    ), call. = FALSE)
    stopping_threshold <- ET_MAX_THRESHOLD
  }
  stopping_threshold
}

#' Solve the mean score equations of the response model
#'
#' Starts at zero. The equations are solved for centred and scaled covariates and
#' divided by the sum of weights, so the result does not depend on the scale of the
#' weights, on units or on the origin of the variables. Without centring, an outcome
#' far from zero is almost collinear with the intercept, and a point where only the sum
#' of both is right passed as a solution.
#'
#' @param score Function of the parameter vector returning the summed score.
#' @param names Parameter names.
#' @param center,scale Mean and standard deviation of each column of the response
#'   model; 0 and 1 for the intercept, which is the first.
#' @param weight_sum Sum of the design weights.
#' @param threshold Tolerance for the largest normalized score.
#' @param control User options for \code{nleqslv::nleqslv()}, which may contain
#'   \code{method} and \code{global}.
#' @return The output of \code{nleqslv}, with \code{x} on the original scale.
#' @keywords internal
#' @noRd
et_solve <- function(score, names, center, scale, weight_sum, threshold, control = list()) {
  scale[!is.finite(scale) | scale <= 0] <- 1
  original <- function(phi) {
    theta <- phi / scale
    theta[1L] <- theta[1L] - sum(center[-1L] * theta[-1L])
    theta
  }
  target <- function(phi) {
    s <- as.numeric(score(original(phi)))
    (s - center * s[1L]) / (weight_sum * scale)
  }

  top <- control[names(control) %in% c("method", "global")]
  control <- control[!names(control) %in% c("method", "global")]
  # covariates have variance 1: longer steps led to solutions with extreme coefficients
  # although there was one close to the start (6 of 45 samples of 600 units with 8% response)
  control <- utils::modifyList(list(ftol = threshold, stepmax = 1), control)

  solution <- do.call(nleqslv::nleqslv, c(
    list(x = rep(0, length(scale)), fn = target, control = control),
    utils::modifyList(list(method = "Newton"), top)
  ))
  solution$x <- setNames(original(solution$x), names)
  solution
}

#' Did the solver find a root?
#'
#' Codes above 4 mean a singular or unusable Jacobian. Otherwise the size of the
#' score decides, because code 2 (small steps) also occurs away from a root.
#'
#' @keywords internal
#' @noRd
et_converged <- function(solution, threshold) {
  all(is.finite(solution$x)) && all(is.finite(solution$fvec)) &&
    solution$termcd %in% 1:4 && max(abs(solution$fvec)) <= max(threshold, 1e-6)
}
