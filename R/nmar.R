#' @title Not Missing at Random Estimation
#'
#' @description Interface for NMAR estimation.
#' \code{nmar()} validates basic inputs and dispatches to an engine (for example
#' \code{\link{el_engine}}). The engine controls the estimation method and
#' interprets \code{formula}. See the engine documentation for model-specific
#' requirements.
#'
#' @param formula A two-sided formula. Engines support a partitioned
#' right-hand side via \code{|}, for example
#' \code{y_miss ~ block1_vars | block2_vars}. The meaning of these blocks is
#' engine-specific (see the engine documentation). In the common
#' "missing values indicate nonresponse" workflow, the left-hand side is the
#' outcome with \code{NA} values for nonrespondents.
#' @param data A \code{data.frame} or a \code{survey.design} containing the
#' variables referenced by \code{formula}. Sampling weights of a \code{data.frame}
#' are given in \code{weights}.
#' @param engine An NMAR engine configuration object created by
#' \code{\link{el_engine}}, \code{\link{exptilt_engine}}, or
#' \code{\link{exptilt_nonparam_engine}}, or
#' \code{\link{induced_logit_engine}}. This object defines the estimation method
#' and tuning parameters.
#' @param trace_level Integer 0-3; controls verbosity during estimation
#' (default \code{0}):
#' \itemize{
#' \item 0: no output,
#' \item 1: major steps only (initialization, convergence, final results),
#' \item 2: also the response model and key diagnostics,
#' \item 3: also the settings of the solver and further details.
#' }
#' \code{\link{induced_logit_engine}} prints nothing.
#' @param weights Sampling weights for a \code{data.frame}: a column of \code{data}
#' (\code{weights = w}), a formula (\code{weights = ~w}) or a numeric vector. They are
#' looked up first in \code{data}, as in \code{\link[stats]{lm}}. The result is that of
#' \code{data = survey::svydesign(ids = ~1, weights = ~w, data = data)}: units are taken
#' as sampled independently, and standard errors refer to the finite population. If the
#' sample has strata, clusters or a finite population correction, give a
#' \code{survey.design} in \code{data} instead. Needs the package \pkg{survey}.
#' \code{\link{mbc_engine}} and \code{\link{multirobust_engine}} do not support weights.
#'
#' @return An object of class \code{"nmar_result"} with an engine-specific subclass
#' (for example \code{"nmar_result_el"}). Use \code{summary()},
#' \code{\link{se}}, \code{confint()}, \code{weights()}, \code{coef()},
#' \code{fitted()}, and \code{generics::tidy()} / \code{generics::glance()} to
#' access estimates, standard errors, weights, and diagnostics.
#'
#' @seealso \code{\link{el_engine}}, \code{\link{exptilt_engine}},
#' \code{\link{exptilt_nonparam_engine}}, \code{\link{induced_logit_engine}},
#' \code{\link{summary.nmar_result}}, \code{\link{weights.nmar_result}}
#'
#' @examples
#' set.seed(1)
#' n <- 200
#' x1 <- rnorm(n)
#' z1 <- rnorm(n)
#' x2 <- rnorm(n)
#' y_true <- 0.5 + 0.3 * x1 + 0.3 * x2 + 0.2 * z1 + rnorm(n, sd = 0.3)
#' resp <- rbinom(n, 1, plogis(2 + 0.1 * y_true + 0.1 * z1))
#' if (all(resp == 1)) resp[sample.int(n, 1)] <- 0L
#' y_obs <- ifelse(resp == 1, y_true, NA_real_)
#'
#' # Empirical likelihood engine
#' df_el <- data.frame(Y_miss = y_obs, X = x1, X2 = x2, Z = z1)
#' eng_el <- el_engine(variance_method = "none")
#' fit_el <- nmar(Y_miss ~ X + X2 | Z, data = df_el, engine = eng_el)
#' summary(fit_el)
#'
#' \donttest{
#' # Exponential tilting engine
#' dat_et <- data.frame(y = y_obs, x2 = z1, x1 = x1)
#' eng_et <- exptilt_engine(
#'   y_dens = "normal",
#'   family = "logit",
#'   variance_method = "none"
#' )
#' fit_et <- nmar(y ~ x2 | x1, data = dat_et, engine = eng_et)
#' summary(fit_et)
#'
#' # Survey design
#' if (requireNamespace("survey", quietly = TRUE)) {
#'   w <- runif(n, 0.5, 2)
#'   des <- survey::svydesign(ids = ~1, weights = ~w,
#'                            data = data.frame(Y_miss = y_obs, X = x1, X2 = x2, Z = z1))
#'   eng_svy <- el_engine(variance_method = "none")
#'   fit_svy <- nmar(Y_miss ~ X + X2 | Z, data = des, engine = eng_svy)
#'   summary(fit_svy)
#'
#'   # The same with the argument `weights`
#'   nmar(Y_miss ~ X + X2 | Z, data = df_el, engine = eng_svy, weights = w)
#' }
#'
#' # Bootstrap variance usage
#' # future.apply is optional, if installed, bootstrap may run in parallel under
#' # the user's future::plan()
#' set.seed(2)
#' eng_boot <- el_engine(
#'   variance_method = "bootstrap",
#'   bootstrap_reps = 20
#' )
#' fit_boot <- nmar(Y_miss ~ X + X2 | Z, data = df_el, engine = eng_boot)
#' se(fit_boot)
#' }
#' @keywords nmar
#' @export
nmar <- function(formula, data, engine, trace_level = 0, weights = NULL) {
  if (missing(engine) || !inherits(engine, "nmar_engine")) {
    stop("`engine` must be the result of an engine function, with parentheses: ",
         "engine = calib_engine().", call. = FALSE)
  }

  validator_assert_choice(trace_level, choices = 0:3, name = "trace_level")
  validate_data(data)
  validator_assert_formula_two_sided(formula, name = "formula")
  w <- eval(substitute(weights), if (inherits(data, "survey.design")) data$variables else data,
            parent.frame())
  if (!is.null(w)) data <- nmar_weighted_design(data, w)

  res <- run_engine(engine, formula, data, trace_level)

  nmar_call <- match.call()
  nmar_call$formula <- formula
  if (is.null(res$meta) || !is.list(res$meta)) res$meta <- list()
  res$meta$call <- nmar_call
  if (!is.null(w)) {
    e <- substitute(weights)
    res$meta$weights <- if (is.numeric(e)) paste0("<", length(e), " numbers>") else
      deparse1(e, width.cutoff = 60L)
  }
  res
}

# Design with independent units for nmar(weights = ).
nmar_weighted_design <- function(data, w) {
  fail <- function(...) stop("`weights` ", ..., call. = FALSE)
  if (inherits(data, "survey.design")) {
    fail("cannot be used with a survey design: the weights are already in the design.")
  }
  if (inherits(w, "formula")) {
    if (length(w) != 2L || length(all.vars(w)) != 1L) {
      fail("must have one variable if it is a formula, for example ~w.")
    }
    w <- eval(w[[2L]], data, environment(w))
  }
  if (!is.numeric(w)) fail("must be numeric.")
  if (length(w) != nrow(data)) {
    fail("must have one number for each of the ", nrow(data), " rows of the data; it has ",
         length(w), ".")
  }
  w <- as.numeric(w)
  if (!all(is.finite(w))) fail("has missing or infinite values.")
  if (any(w < 0)) fail("has negative values.")
  if (all(w == 0)) fail("is all zero.")
  if (!requireNamespace("survey", quietly = TRUE)) {
    fail("needs the package 'survey'. Install it with install.packages(\"survey\").")
  }
  survey::svydesign(ids = ~1, weights = w, data = data)
}

run_engine <- function(engine, formula, data, trace_level) {
  UseMethod("run_engine")
}
