#' Estimation with nonresponse that is not missing at random
#'
#' Estimates the population mean of a variable whose missing values depend on the variable
#' itself. The methods differ in the models that they need, see \emph{Methods}.
#'
#' @details
#' \strong{Formula:} \code{y ~ a | b}.
#' \itemize{
#' \item Left of \code{|}: the covariates of the outcome model. Methods without an outcome
#' model (\code{"calib"}, \code{"el"}) reproduce the totals of these covariates.
#' \item Right of \code{|}: the covariates of the selection model, the model for the
#' probability of response.
#' \item The outcome \code{y} is always in the selection model. You can write it there to
#' make this visible: \code{y ~ a | y + b} and \code{y ~ a | b} are the same model.
#' Without it the formula does \emph{not} mean response at random. Interactions with
#' \code{y} are not possible in the formula.
#' \item An instrument, a covariate that stands only left of \code{|}, is needed to identify
#' the effect of \code{y} (in Heckman's model only right of it).
#' }
#' \code{method_multibc()} and \code{method_multirobust()} combine several models: their formula
#' is \code{y ~ a}, and the models are given in lists.
#'
#' \strong{Methods:} the name, if the defaults are fine, or the function with options:
#' \code{method = "exptilt"} or \code{method = method_exptilt(score = "riddles")}.
#' \tabular{lll}{
#' \code{method} \tab Function \tab Method \cr
#' \code{"calib"} \tab \code{\link{method_calib}} \tab calibration weighting \cr
#' \code{"el"} \tab \code{\link{method_el}} \tab empirical likelihood \cr
#' \code{"exptilt"} \tab \code{\link{method_exptilt}} \tab exponential tilting \cr
#' \code{"exptilt_categorical"} \tab \code{\link{method_exptilt_categorical}} \tab exponential tilting for categorical outcomes \cr
#' \code{"semiparametric"} \tab \code{\link{method_semiparametric}} \tab any effect of the covariates on response \cr
#' \code{"selection"} \tab \code{\link{method_selection}} \tab selection models, Heckman's model \cr
#' \code{"induced_logit"} \tab \code{\link{method_induced_logit}} \tab induced logistic regression \cr
#' \tab \code{\link{method_multibc}} \tab multiple bias calibration \cr
#' \tab \code{\link{method_multirobust}} \tab multiply robust calibration
#' }
#'
#' @param formula A formula \code{y ~ a | b}, see Details. The outcome \code{y} is \code{NA}
#' for nonrespondents.
#' @param data A \code{data.frame} or a \code{survey.design} containing the
#' variables referenced by \code{formula}. Sampling weights of a \code{data.frame}
#' are given in \code{weights}.
#' @param method Name of a method, for example \code{"calib"}, or the result of its function
#' with options, for example \code{method_calib(link = "probit")}, see Details.
#' @param trace_level Integer 0-3; controls verbosity during estimation
#' (default \code{0}):
#' \itemize{
#' \item 0: no output,
#' \item 1: major steps only (initialization, convergence, final results),
#' \item 2: also the response model and key diagnostics,
#' \item 3: also the settings of the solver and further details.
#' }
#' \code{\link{method_induced_logit}} prints nothing.
#' @param weights Sampling weights for a \code{data.frame}: a column of \code{data}
#' (\code{weights = w}), a formula (\code{weights = ~w}) or a numeric vector. They are
#' looked up first in \code{data}, as in \code{\link[stats]{lm}}. The result is that of
#' \code{data = survey::svydesign(ids = ~1, weights = ~w, data = data)}: units are taken
#' as sampled independently, and standard errors refer to the finite population. If the
#' sample has strata, clusters or a finite population correction, give a
#' \code{survey.design} in \code{data} instead. Needs the package \pkg{survey}.
#' \code{\link{method_multibc}} and \code{\link{method_multirobust}} do not support weights.
#' @param counts Numbers of units for a \code{data.frame} with one row for each combination of
#' values, such as a table: a column of \code{data}, a formula or a numeric vector, as for
#' \code{weights}. A row with count 5 is the same as five equal rows; weights and fitted values
#' in the result are those of the single units. Counts are numbers of sampled units. Sums of
#' survey weights belong to \code{weights}; both can be given, \code{weights} is then the weight
#' of one unit of the row.
#'
#' @return An object of class \code{"nmar_result"} with a subclass for the method
#' (for example \code{"nmar_result_el"}). Use \code{summary()},
#' \code{\link{se}}, \code{confint()}, \code{weights()}, \code{coef()},
#' \code{fitted()}, and \code{generics::tidy()} / \code{generics::glance()} to
#' access estimates, standard errors, weights, and diagnostics.
#'
#' @seealso \code{\link{summary.nmar_result}}, \code{\link{weights.nmar_result}}; for the
#' result: \code{\link{nmar_diagnostics}}, \code{\link{nmar_replicate}},
#' \code{\link{nmar_impute}}
#'
#' @examples
#' set.seed(1)
#' x1 <- rnorm(500)
#' x2 <- rnorm(500)
#' y <- 1 + x1 + x2 + rnorm(500)
#' y[runif(500) > plogis(1.5 - 0.5 * y)] <- NA
#' d <- data.frame(y, x1, x2, w = runif(500, 0.5, 2))
#'
#' # by name; x1 is the instrument
#' fit <- nmar(y ~ x1 + x2 | x2, data = d, method = "calib")
#' summary(fit)
#' head(weights(fit, scale = "population"))
#'
#' # the same model, with the outcome written on the right side
#' nmar(y ~ x1 + x2 | y + x2, data = d, method = "calib")
#'
#' # with options of the method
#' nmar(y ~ x1 + x2 | x2, data = d, method = method_exptilt(score = "riddles"))
#'
#' # a table with the number of units in each row
#' tab <- data.frame(vote = c("A", "B", NA, "A", "B", NA), age = rep(c("old", "young"), each = 3),
#'                   n = c(60, 25, 15, 20, 45, 35))
#' nmar(vote ~ age, data = tab, method = "exptilt_categorical", counts = n)
#'
#' if (requireNamespace("survey", quietly = TRUE)) {
#'   # survey design, or sampling weights for a data frame
#'   des <- survey::svydesign(ids = ~1, weights = ~w, data = d)
#'   nmar(y ~ x1 + x2 | x2, data = des, method = "el")
#'   nmar(y ~ x1 + x2 | x2, data = d, method = "el", weights = w)
#' }
#' @keywords nmar
#' @export
nmar <- function(formula, data, method, trace_level = 0, weights = NULL, counts = NULL) {
  if (missing(method)) {
    stop("`method` is missing, for example method = \"calib\". ", .methods_text(), call. = FALSE)
  }
  method <- .get_method(method)

  validator_assert_choice(trace_level, choices = 0:3, name = "trace_level")
  validate_data(data)
  validator_assert_formula_two_sided(formula, name = "formula")
  w <- eval(substitute(weights), if (inherits(data, "survey.design")) data$variables else data,
            parent.frame())
  k <- eval(substitute(counts), if (inherits(data, "survey.design")) data$variables else data,
            parent.frame())
  if (!is.null(k)) {
    i <- .count_rows(data, k)
    if (is.numeric(w) && length(w) == nrow(data)) w <- w[i]
    data <- data[i, , drop = FALSE]
    rownames(data) <- NULL
  }
  if (!is.null(w)) data <- nmar_weighted_design(data, w)

  res <- run_engine(method, .drop_outcome(formula), data, trace_level)

  nmar_call <- match.call()
  nmar_call$formula <- formula
  if (is.null(res$meta) || !is.list(res$meta)) res$meta <- list()
  res$meta$call <- nmar_call
  res$meta$formula <- formula
  if (!is.null(w)) {
    e <- substitute(weights)
    res$meta$weights <- if (is.numeric(e)) paste0("<", length(e), " numbers>") else
      deparse1(e, width.cutoff = 60L)
  }
  res
}

# Methods by name. .methods_plain work without options; the others need lists of models.
.methods_plain <- c("calib", "el", "exptilt", "exptilt_categorical", "semiparametric",
                    "selection", "induced_logit")
.methods_options <- c(multibc = "response = list(...), validation = ...",
                      multirobust = "pairs = list(...)")

.methods_text <- function() {
  paste0("Methods: ", paste0("\"", .methods_plain, "\"", collapse = ", "), "; with options: ",
         paste0("method_", names(.methods_options), "()", collapse = ", "), ".")
}

# `method` of nmar(): a name, the result of a function method_*(), or such a function.
.get_method <- function(method) {
  if (is.function(method)) method <- method()
  if (inherits(method, "nmar_engine")) return(method)
  if (!is.character(method) || length(method) != 1L || is.na(method)) {
    stop("`method` must be the name of a method or the result of its function, for example ",
         "method = \"exptilt\" or method = method_exptilt(score = \"riddles\").", call. = FALSE)
  }
  if (method %in% names(.methods_options)) {
    stop("This method needs options: method = method_", method, "(",
         .methods_options[[method]], "), see ?method_", method, ".", call. = FALSE)
  }
  if (!method %in% .methods_plain) {
    stop("There is no method \"", method, "\". ", .methods_text(), call. = FALSE)
  }
  get(paste0("method_", method), envir = environment(.get_method), mode = "function")()
}

# Name of a method from its object, "exptilt" for method_exptilt().
.method_name <- function(x) {
  if (inherits(x, "nmar_engine_method")) x$method else sub("nmar_engine_", "", class(x)[1L])
}

# The outcome may stand right of `|` to show that response depends on it: y ~ a | y + b is
# y ~ a | b. Interactions with it stay in the formula; the methods stop at them.
.drop_outcome <- function(formula) {
  rhs <- formula[[3L]]
  if (!is.call(rhs) || !identical(rhs[[1L]], as.name("|"))) return(formula)
  y <- formula[[2L]]
  drop <- function(e) {                      # NULL: nothing is left
    if (identical(e, y)) return(NULL)
    if (is.call(e) && identical(e[[1L]], as.name("("))) {
      i <- drop(e[[2L]])
      return(if (identical(i, e[[2L]])) e else i)
    }
    if (!is.call(e) || !identical(e[[1L]], as.name("+")) || length(e) != 3L) return(e)
    l <- drop(e[[2L]])
    r <- drop(e[[3L]])
    if (is.null(l)) r else if (is.null(r)) l else call("+", l, r)
  }
  b <- drop(rhs[[3L]])
  formula[[3L]][[3L]] <- if (is.null(b)) 1 else b
  formula
}

# Row numbers of the units for nmar(counts = ): row j stands for counts[j] units.
.count_rows <- function(data, k) {
  fail <- function(...) stop("`counts` ", ..., call. = FALSE)
  if (inherits(data, "survey.design")) fail("cannot be used with a survey design.")
  if (inherits(k, "formula")) {
    if (length(k) != 2L || length(all.vars(k)) != 1L) {
      fail("must have one variable if it is a formula, for example ~n.")
    }
    k <- eval(k[[2L]], data, environment(k))
  }
  if (!is.numeric(k)) fail("must be numeric.")
  if (length(k) != nrow(data)) {
    fail("must have one number for each of the ", nrow(data), " rows of the data; it has ",
         length(k), ".")
  }
  if (!all(is.finite(k))) fail("has missing or infinite values.")
  if (any(k < 0 | k != round(k))) {
    fail("must be whole numbers of units. Sums of survey weights belong to `weights`.")
  }
  if (sum(k) == 0) fail("is all zero.")
  rep(seq_len(nrow(data)), k)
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
