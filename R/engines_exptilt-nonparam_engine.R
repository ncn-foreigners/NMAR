#' Nonparametric exponential tilting engine for NMAR
#'
#' Constructs a configuration for the nonparametric exponential tilting estimator
#' under nonignorable nonresponse.
#' This engine implements the "Fully Nonparametric Approach" from \strong{Appendix 2}
#' of Riddles et al. (2016). The estimator uses an
#' Expectation-Maximization (EM) algorithm to directly estimate the
#' nonresponse odds \eqn{O(x_1, y)} for aggregated, categorical data.
#'
#' @param refusal_col character; the column name in \code{data} that contains
#'   the aggregated counts of non-respondents (refusals).
#' @param max_iter integer; the maximum number of iterations for the EM algorithm.
#' @param tol_value numeric; the convergence tolerance for the EM algorithm. The
#'   loop stops when the sum of absolute changes in the odds matrix is
#'   less than this value. EM can be slow: the \code{voting} data need up to 3000
#'   iterations, tables with a weak instrument more. A warning is given when
#'   \code{max_iter} is reached first.
#'
#' @details
#' This engine is designed for cases where all variables (outcomes \eqn{Y},
#' response predictors \eqn{X_1}, and instrumental variables \eqn{X_2}) are categorical,
#' and the input \code{data} is pre-aggregated into strata.
#'
#' The method assumes an instrumental variable \eqn{X_2} is available. The
#' response probability is assumed to depend on \eqn{X_1} and \eqn{Y}, but \emph{not}
#' on \eqn{X_2}. In the formula \eqn{X_1} stands left of \code{|} and
#' \eqn{X_2} right of it.
#'
#' The model is identified if, for every value of \eqn{X_1}, the instrument has at
#' least as many categories as the outcome and the distribution of the outcome
#' differs between them. Otherwise a warning is given, because the estimate
#' depends on the starting value. Cells with nonrespondents but no respondents are
#' an error. Standard errors are not available: \code{\link{categorical_engine}} with
#' \code{interactions = TRUE} gives the same estimates with standard errors.
#'
#' The EM algorithm iteratively solves for the nonresponse odds:
#' \deqn{
#' O^{(t+1)}(x_1^*, y^*) = \frac{M_{y^*x_1^*}^{(t)}}{N_{y^*x_1^*}}
#' }
#' where \eqn{M_{y^*x_1^*}^{(t)}} is the expected count of non-respondents
#' (calculated in the E-step) and \eqn{N_{y^*x_1^*}} is the observed count
#' of respondents for a given stratum \eqn{(x_1, y)}.
#'
#' The final output from the \code{\link{nmar}} call is an object containing
#' \code{data_final}, an aggregated data frame where the original
#' 'refusal' counts have been redistributed into the outcome columns
#' (e.g., 'Voted_A', 'Voted_B') as expected non-respondent counts.
#'
#' @return An engine object of class \code{c("nmar_engine_exptilt_nonparam","nmar_engine")}.
#'   This is a configuration list; it is not a fit. Pass it to \link{nmar}.
#'
#' @references
#' Minsun Kim Riddles, Jae Kwang Kim, Jongho Im
#' A Propensity-score-adjustment Method for Nonignorable Nonresponse
#' \emph{Journal of Survey Statistics and Methodology}, Volume 4, Issue 2, June 2016, Pages 215–245.
#' (See \strong{Appendix 2} for this specific method).
#'
#' @examples
#' # Exit poll of Riddles et al. (2016, Table 9). As in the paper, response depends
#' # on age and the vote, and gender is the instrument. Two genders can identify two
#' # outcomes, so parties other than A are taken together.
#' data(voting)
#' voting$Not_A <- voting$Voted_B + voting$Other
#'
#' fit <- nmar(
#'   Voted_A + Not_A ~ Age_group | Gender,
#'   data = voting,
#'   engine = exptilt_nonparam_engine(refusal_col = "Refusal")
#' )
#'
#' # Respondents and expected nonrespondents
#' fit$data_final
#' # Share of party A: 51.7%, official result 51.2%, respondents 48.5%
#' colSums(fit$data_final[c("Voted_A", "Not_A")]) / sum(voting$Total)
#' @keywords engine
#' @export
exptilt_nonparam_engine <- function(
    refusal_col = '',
    max_iter = 20000,
    tol_value = 1e-6) {

  validator_assert_positive_integer(max_iter, name = "max_iter")
  validator_assert_number(tol_value, name = "tol_value", min = 0, max = Inf)

  engine <- list(
    refusal_col = refusal_col,
    max_iter = max_iter,
    tol_value = tol_value
  )
  class(engine) <- c("nmar_engine_exptilt_nonparam", "nmar_engine")
  engine
}
