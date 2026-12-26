# User interface -----------------------------------------------------------

# Column of `data` (by name) or a vector of length n.
.get_var <- function(x, data, n, what) {
  if (is.null(x)) return(NULL)
  if (is.character(x) && length(x) == 1L && x %in% names(data)) return(data[[x]])
  if (length(x) != n) stop("`", what, "` must be a column name of `data` or a ",
                           "vector of length nrow(data).", call. = FALSE)
  x
}

# Drop columns that are linear combinations of others among respondents.
.drop_aliased <- function(M, R, what) {
  al <- .aliased(M[R, , drop = FALSE])
  if (length(al)) {
    warning("Dropped from the ", what, " (linear combinations of other columns ",
            "among respondents): ", paste(al, collapse = ", "), ".",
            call. = FALSE)
  }
  list(M = M[, setdiff(colnames(M), al), drop = FALSE], aliased = al)
}

# A known total can only be reproduced with positive weights if the implied
# population mean lies inside the respondents' range of the variable.
.check_totals <- function(C, tot, N) {
  mn <- tot / N
  lo <- apply(C, 2L, min)
  hi <- apply(C, 2L, max)
  tolr <- 1e-8 * pmax(abs(lo), abs(hi), 1)
  bad <- ifelse(hi - lo <= tolr, abs(mn - lo) > tolr, mn <= lo | mn >= hi)
  if (any(bad)) {
    j <- which(bad)
    stop("No positive weights can reproduce the following totals, because the ",
         "implied population mean is outside the respondents' range: ",
         paste0(colnames(C)[j], " (mean ", signif(mn[j], 4), ", range ",
                signif(lo[j], 4), " to ", signif(hi[j], 4), ")",
                collapse = "; "), ".", call. = FALSE)
  }
}

# Source of every total, for print methods.
.totals_from <- function(tot, d) {
  v <- if (is.null(d$TV)) character(0) else rownames(d$TV)
  stats::setNames(ifelse(names(tot) %in% d$own, "sample",
                         ifelse(names(tot) %in% v, "external", "known")), names(tot))
}

# Direct effects of excluded covariates as a vector over the columns of X.
.delta_x <- function(delta, d) {
  nm <- names(delta)
  if (!is.numeric(delta) || is.null(nm) || anyNA(delta) || anyDuplicated(nm)) {
    stop("Direct effects must be a named numeric vector without NA or repeated ",
         "names.")
  }
  bad <- setdiff(nm, setdiff(colnames(d$X), colnames(d$V)))
  if (length(bad)) {
    stop("Direct effects are for outcome-model columns outside the response ",
         "model; not among them: ", paste(bad, collapse = ", "), ".")
  }
  out <- numeric(ncol(d$X))
  out[match(nm, colnames(d$X))] <- delta
  out
}

# Coefficients, estimates and standard errors from the solution `fit` of the
# estimating equations; `out` is the incomplete ps_nmar object.
.finish_fit <- function(out, fit, seed = NULL) {
  d <- out$d
  nr <- out$nr
  nm <- out$names$xi
  xi <- fit$xi
  model <- d$model
  method <- d$method
  link <- d$link$name
  out$converged <- isTRUE(fit$converged)
  out$iterations <- fit$iterations
  out$N_hat <- .N_hat(d, nr)
  out$vcov <- out$p_obs <- out$pi_marg <- NULL
  if (!out$converged) {
    warning("The solver did not converge",
            if (!is.null(fit$reason)) paste0(" (", fit$reason, ")"),
            "; all estimates are set to NA. The last iterate is in ",
            "`$last_iterate`. Check the totals, the excluded covariates and ",
            "the scale of the outcome. nmar_weak_ci() does not need the point ",
            "estimate.", call. = FALSE)
    out$last_iterate <- stats::setNames(xi, nm)
    xi[] <- NA_real_
  }
  names(xi) <- nm
  s <- .split(xi, d)
  fill <- function(b, est, all) {
    o <- stats::setNames(rep(NA_real_, length(all)), all)
    o[est] <- b
    o
  }
  out$coefficients <- list(
    outcome = fill(unname(s$beta), colnames(d$X), out$names$X),
    dispersion = unname(s$disp),
    response = c(fill(unname(s$gV), colnames(d$V), out$names$V),
                 stats::setNames(unname(s$gy), out$ynm)))
  if (is.null(d$fam)) out$coefficients$sigma <- unname(s$sigma)
  names(out$coefficients$dispersion) <- d$dnames
  out$xi <- xi
  out$se <- c(Y1_sandwich = NA_real_, Y2_sandwich = NA_real_,
              Y3_sandwich = NA_real_, Y1_lin_rand = NA_real_,
              Y1_lin_model = NA_real_)
  if (!out$converged) {
    out$estimates <- c(Y1 = NA_real_, Y2 = NA_real_, Y3 = NA_real_,
                       naive = sum(d$w * d$g(d$y)) / sum(d$w))
    return(out)
  }

  # ---- estimates and standard errors ----
  x <- unname(xi)
  if (abs(out$N_hat / d$N - 1) > 0.1) {
    warning("The weights add up to ", signif(out$N_hat, 7), ", N is ",
            format(d$N, scientific = FALSE), ". The response probability then ",
            "contains the difference: the weighted mean is not affected, means with ",
            "imputed values are wrong. Use weights that add up to about N.", call. = FALSE)
  }
  if (is.null(d$fam) && link == "probit" && abs(s$gy) * s$sigma >= 1) {
    warning("|gamma_y| sigma >= 1 with a probit link: E(1/p) is infinite, so ",
            "the weighted mean has no finite variance.", call. = FALSE)
  }
  if (!is.null(d$fam)) {
    fin <- function(k) all(d$fam$finite_ip(
      d$fam$linkinv(drop(d$X %*% s$beta)), s$disp, s$gy, link, k))
    if (model == "sample") {                     # Var needs E_S(1/p) only
      if (!fin(1)) {
        warning("E(1/p) is infinite in the sample for some covariate values under ",
                "the fitted models: the weighted mean",
                if (method != "mle") " and the calibration equations have" else " has",
                " no finite variance, and standard errors are unreliable.",
                call. = FALSE)
      }
    } else if (!fin(1)) {
      warning("E_R(1/p) is infinite for some covariate values under the fitted ",
              "models, so they are not compatible; means with imputed values are ",
              "unavailable.",
              call. = FALSE)
    } else if (!fin(2)) {
      warning("E_R(1/p^2) is infinite for some covariate values under the ",
              "fitted models: the weighted mean", if (method == "chang_kott")
                " and the calibration equations have" else " has",
              " no finite variance. Prefer a mean with imputed values",
              if (method == "chang_kott") " with method = \"mip\"", ".",
              call. = FALSE)
    }
  }
  out$p_obs <- .p_obs(x, d)
  out$pi_marg <- .pi_marg(x, d)
  out$estimates <- .with_seed(seed, .estimators(x, d, nr, out$imputation, out$M))
  sw <- tryCatch(.sandwich(x, d, nr, out$design, out$imputation, out$M,
                           fixed = out$sampling != "poisson"), error = function(e) e)
  if (inherits(sw, "error")) {
    warning("The variance could not be computed: ", conditionMessage(sw),
            call. = FALSE)
  } else if (is.null(sw)) {
    warning("The sandwich variance could not be computed (singular Jacobian): ",
            "gamma is not, or only weakly, identified.", call. = FALSE)
  } else {
    out$vcov <- sw$vcov
    dimnames(out$vcov) <- list(nm, nm)
    out$se[1:3] <- sqrt(pmax(sw$var, 0))
    out$informative_test <- tryCatch(
      .informative_test(x, d, nr, sw$parts, out$design), error = function(e) NULL)
    if (isTRUE(out$informative_test[["p.value"]] < 0.01)) {
      warning("The sampling weights are related to the outcome given the ",
              "covariates (p = ", format.pval(out$informative_test[["p.value"]], 2),
              "): the outcome model and means with imputed values are then biased for ",
              "the population, the weighted mean is not. Consider informative = TRUE.",
              call. = FALSE)
    }
  }
  if (isTRUE(d$el)) {
    s <- .el_profile(x, d, deriv = FALSE)
    df <- ncol(d$Cmat) - d$Q - 1L
    out$cal_factor <- s$k
    out$el_ratio <- c(statistic = 2 * s$value, df = df,
                      p.value = if (df > 0L && is.null(out$design) &&
                                    is.null(d$own) && is.null(d$TV) && .u(d) == 1)
                        stats::pchisq(2 * s$value, df, lower.tail = FALSE) else NA)
  }
  if (model == "sample") {
    out$se["Y1_lin_rand"] <- sqrt(max(.var_lin(x, d), 0))
    if (is.null(d$m) && is.null(d$fam)) {
      out$se["Y1_lin_model"] <- sqrt(max(.var_lin_model(x, d, nr), 0))
    }
  }
  out
}

#' Estimation under not-missing-at-random nonresponse
#'
#' Implements the approach of Pfeffermann and Sikov (2011), who combine a
#' model for the outcome before nonresponse with a response model
#' \eqn{p(y, v; \gamma) = F(v'\gamma_v + \gamma_y y)} and known population
#' totals (\code{model = "sample"}), and the related approach of Sverchkov
#' (2008), who models the outcome among respondents instead
#' (\code{model = "respondents"}). Both cover Gaussian, binary, count and
#' positive outcomes.
#'
#' @details
#' With \code{model = "sample"} the respondents' model is
#' \deqn{f_R(y \mid z) = p(y, v) f_S(y \mid x) / \int p(y, v) f_S(y \mid x) dy,}{
#'   f_R(y|z) = p(y, v) f_S(y|x) / int p(y, v) f_S(y|x) dy,}
#' where \eqn{f_S} is a GLM, by default \eqn{N(x'\beta, \sigma^2)}.
#' With \code{model = "respondents"}, \eqn{f_R(y \mid z)} is a GLM fitted to the
#' respondents, and nonrespondents follow
#' \eqn{f_0(y \mid z) \propto f_R(y \mid z) (1 - p) / p}.
#'
#' The two models differ: a logistic model for the sample does not imply a
#' logistic model for the respondents, and vice versa. \code{Y1} does not depend
#' on this choice to first order; \code{Y2} and \code{Y3} do.
#'
#' At least one covariate with a known total (or, for \code{method = "mip"},
#' one covariate in \code{outcome}) must be excluded from \code{response}.
#' This exclusion restriction identifies \eqn{\gamma_y}; it can be tested in
#' part with \code{\link{nmar_diagnostics}}.
#'
#' \strong{Survey designs.} With \code{design}, the variance of every
#' estimator is that of the total of its linearised contributions, computed by the
#' survey package from the strata, clusters, stages and finite population
#' corrections, or from the replicate weights. If the design has a finite
#' population correction, this misses the part of the response variance that
#' does not vanish when the whole population is sampled, and an estimate of it
#' is added. The calibration equations use the weights of the design as they are.
#' If the design object is already calibrated, its weights should not have been
#' adjusted for nonresponse. Intervals use \eqn{t} quantiles with
#' \code{survey::degf()} degrees of freedom. For replicate estimates and a
#' design object with the final weights see \code{\link{nmar_replicate}}.
#'
#' @param outcome Two-sided formula of the outcome model: for the outcome
#'   before nonresponse (\code{model = "sample"}) or among respondents
#'   (\code{model = "respondents"}).
#' @param response One-sided formula with the covariates \eqn{v} of the
#'   response model; the outcome \eqn{y} enters automatically. Must contain an
#'   intercept.
#' @param data Data frame with one row per sampled unit (respondents and
#'   nonrespondents). Outcomes of nonrespondents are \code{NA}; their
#'   covariates and weights may be \code{NA}. If only respondents are supplied,
#'   the share of nonrespondents is taken from N. \code{Y1} is the same,
#'   \code{Y2} is not available, and standard errors with strata, clusters or a
#'   design ignore sampled units and clusters that are not in the data.
#'   Alternatively a survey design object, see \code{design}.
#' @param pop_totals Named vector of known population totals, with
#'   \code{"(Intercept)"} = N. Names match columns of the model matrices.
#'   \code{method = "calibration"} needs totals of all response-model columns
#'   and of at least one outcome-model column outside the response model.
#'   Totals that are estimated from the sample itself or from another survey can
#'   be given in the forms described in \code{\link{nmar_totals}}; the standard
#'   errors then include their sampling error.
#' @param weights Sampling weights \eqn{w_i = 1/\pi_i}: column name or numeric
#'   vector. Default 1. Must be positive.
#' @param resp Response indicator: column name or logical vector. Default
#'   \code{!is.na(y)}.
#' @param method \code{"calibration"} (eq. 15a-15b with 18a-18b, solved jointly),
#'   \code{"chang_kott"} (eq. 19, using all known totals), \code{"el"} (empirical
#'   likelihood with all known totals; the same as \code{"chang_kott"} if there
#'   are as many totals as response parameters, less biased if there are many
#'   more), \code{"mle"} (full
#'   respondents' likelihood, eq. 15-16; diagnostic use only) or \code{"mip"}
#'   (mean-score equations of Sverchkov, 2008, and Riddles, Kim and Im, 2016;
#'   needs the covariates of nonrespondents). \code{"calibration"} and
#'   \code{"mle"} require \code{model = "sample"}, \code{"mip"} requires
#'   \code{model = "respondents"}. Default:
#'   \code{"calibration"} for the sample model; for the respondents' model
#'   \code{"chang_kott"} if totals of covariates are given, else \code{"mip"}.
#' @param calib One-sided formula of calibration variables for
#'   \code{method = "chang_kott"} or \code{"el"}; default: all columns of both
#'   model matrices with known totals.
#' @param link Link of the response model.
#' @param target Function \eqn{g} mapping the modelled outcome to the target
#'   variable whose population mean is estimated (e.g. \code{exp} when the
#'   model is fitted to log income). Default identity.
#' @param imputation \code{"draw"}: average of \code{M} draws from
#'   \eqn{\hat f_{R^c}} (as in the paper); \code{"mean"}: conditional
#'   expectation (eq. 24), computed by quadrature.
#' @param M Number of imputations per nonrespondent.
#' @param model \code{"sample"} or \code{"respondents"}; see Details.
#' @param family Family of the outcome model: \code{gaussian}, \code{binomial}
#'   (0/1 outcome), \code{poisson} or \code{Gamma}, with any link, or a
#'   distribution of the package \pkg{distributions3} made by
#'   \code{\link{nmar_family}}.
#' @param strata,cluster Optional first-stage strata and primary sampling
#'   units: column names or vectors. If given, standard errors use the
#'   between-PSU variance of the linearised estimator (with-replacement
#'   approximation) and \code{pop_totals} must refer to the population, not to
#'   the sample. For other designs use \code{design}.
#' @param sampling Approximation to the first-phase design used for standard
#'   errors when no \code{strata}, \code{cluster} or \code{design} are given:
#'   \code{"fixed"} (fixed sample size), \code{"poisson"} (Poisson sampling) or
#'   \code{"wr"} (the sampling fraction is ignored: the population is much
#'   larger than the sum of the weights). With the first two and all weights
#'   equal to 1 the sample is the population, and only nonresponse contributes to
#'   the standard errors. \code{"wr"} is the default if neither weights nor a
#'   design are given.
#' @param informative Set to TRUE if, given the covariates, the sampling
#'   probabilities depend on the outcome. The outcome model then describes the
#'   population (\code{model = "sample"}) or the population units that would
#'   respond (\code{model = "respondents"}), and it is fitted with the sampling
#'   weights; the same holds for the mean-score equations. With FALSE, sampling
#'   is assumed noninformative given the covariates. This assumption is tested
#'   when the weights vary, with a warning if p < 0.01 (component
#'   \code{informative_test}).
#' @param delta Optional named vector of fixed direct effects of excluded
#'   covariates (columns of the outcome model that are not in
#'   \code{response}) on the linear predictor of the response model. The
#'   default, no direct effects, is the exclusion restriction. See
#'   \code{\link{nmar_sensitivity}}.
#' @param design Design object of the \pkg{survey} package (from
#'   \code{svydesign()}, \code{svrepdesign()} or \code{as.svrepdesign()}, also
#'   via \pkg{srvyr} or \pkg{svrep}) with all sampled units. It supplies the
#'   data and the sampling weights, and all standard errors and tests use its
#'   variance estimator; see Details.
#' @param control See \code{\link{ps_control}}.
#' @param start Optional starting values for all parameters, in the order of
#'   \code{coef()}.
#' @param seed Optional seed for the imputation draws. The caller's random
#'   number state is not affected.
#'
#' @return Object of class \code{"ps_nmar"}. Among others: \code{coefficients},
#'   \code{estimates} (\code{Y1}: Horvitz-Thompson type; \code{Y2}, \code{Y3}:
#'   imputation with observed and imputed covariates, divided by the sum of the
#'   weights; \code{N}, \code{N_hat}: population size and sum of the weights; \code{naive}),
#'   \code{se} (sandwich standard errors of all three and, for the sample
#'   model, both versions of eq. 29 for \code{Y1}), \code{vcov},
#'   \code{converged}; with \code{method = "el"} also \code{cal_factor}, the
#'   factors that make the weights reproduce all totals, and \code{el_ratio}, a
#'   test of the over-identifying totals. If the solver fails, a warning is issued and all
#'   estimates are \code{NA}.
#' @references
#' Pfeffermann, D. and Sikov, A. (2011). Imputation and estimation under
#' nonignorable nonresponse in household surveys with missing covariate
#' information. \emph{Journal of Official Statistics}, 27(2), 181-209.
#'
#' Pfeffermann, D. (1993). The role of sampling weights when modeling survey
#' data. \emph{International Statistical Review}, 61(2), 317-337.
#'
#' Pfeffermann, D., Preminger, A. and Sikov, A. (2025). Statistical inference
#' under nonignorable sampling and nonresponse - an empirical likelihood
#' approach. \emph{Journal of Survey Statistics and Methodology}, 13(5),
#' 519-551. \doi{10.1093/jssam/smaf015}
#'
#' Riddles, M. K., Kim, J. K. and Im, J. (2016). A propensity-score-adjustment
#' method for nonignorable nonresponse. \emph{Journal of Survey Statistics and
#' Methodology}, 4(2), 215-245.
#'
#' Sverchkov, M. (2008). A new approach to estimation of response probabilities
#' when missing data are not missing at random. \emph{Proceedings of the Survey
#' Research Methods Section, ASA}, 867-874.
#' @seealso \code{\link{nmar_diagnostics}}, \code{\link{nmar_sensitivity}},
#'   \code{\link{nmar_weak_ci}}, \code{\link{nmar_select}}, \code{\link{nmar_bias}},
#'   \code{\link{nmar_replicate}}, \code{\link{nmar_totals}},
#'   \code{\link{nmar_family}},
#'   \code{\link{nmar_boot}}, \code{\link{nmar_gof}}, \code{\link{nmar_impute}}
#' @examples
#' set.seed(1)
#' n <- 1000
#' d <- data.frame(age = runif(n, 25, 64), hh = 1 + rpois(n, 1.5))
#' d$y <- 7 + 0.03 * d$age - 0.1 * d$hh + rnorm(n, 0, 0.4)
#' totals <- colSums(model.matrix(~ age + hh, d))
#' d$y[runif(n) > plogis(6.3 - 0.8 * d$y + 0.1 * d$hh)] <- NA
#' fit <- ps_nmar(y ~ age + hh, ~ hh, data = d, pop_totals = totals, seed = 1)
#' summary(fit)
#'
#' if (requireNamespace("survey", quietly = TRUE)) {
#'   d$w <- 20
#'   des <- survey::svydesign(ids = ~1, weights = ~w, data = d)
#'   # totals estimated from the sample itself
#'   ps_nmar(y ~ age + hh, ~ hh, des, pop_totals = "sample", seed = 1)
#' }
#' @noRd
ps_nmar <- function(outcome, response = ~1, data, pop_totals = NULL,
                    weights = NULL, resp = NULL,
                    method = c("calibration", "chang_kott", "mle", "mip", "el"),
                    calib = NULL, link = c("logit", "probit", "cloglog"),
                    target = NULL, imputation = c("draw", "mean"), M = 5L,
                    model = c("sample", "respondents"),
                    family = stats::gaussian(), strata = NULL, cluster = NULL,
                    sampling = c("fixed", "poisson", "wr"), delta = NULL,
                    control = ps_control(), start = NULL, seed = NULL,
                    informative = FALSE, design = NULL) {
  cl <- match.call()
  model <- match.arg(model)
  auto <- missing(method)
  method <- match.arg(method)
  link <- match.arg(link)
  imputation <- match.arg(imputation)
  auto_s <- missing(sampling)
  sampling <- match.arg(sampling)
  if (missing(data)) data <- NULL
  if (.is_design(data)) {
    if (!is.null(design)) stop("Give the survey design as `data` or as `design`.")
    design <- data
    data <- NULL
  }
  svy <- NULL
  if (!is.null(design)) {
    if (!.is_design(design)) stop("`design` must be a design object of the ",
                                  "survey package.")
    if (!is.null(data)) stop("With `design`, the variables come from the design ",
                             "object; do not give `data`.")
    if (!is.null(weights) || !is.null(strata) || !is.null(cluster)) {
      stop("With `design`, weights, strata and clusters come from the design ",
           "object.")
    }
    svy <- .read_design(design)
    data <- svy$data
  }
  if (is.null(data)) stop("`data` or `design` is required.")
  if (auto && model == "respondents") {
    method <- if (is.list(pop_totals) || is.character(pop_totals) ||
                  length(pop_totals) > 1L) "chang_kott" else "mip"
  }
  # Empirical likelihood shares moments and first-order variance with the
  # Chang-Kott equations; internally it is chang_kott with d$el = TRUE.
  label <- method
  el <- method == "el"
  if (el) method <- "chang_kott"
  if (model == "respondents" && !method %in% c("chang_kott", "mip")) {
    stop("model = \"respondents\" needs method = \"chang_kott\", \"el\" or ",
         "\"mip\".")
  }
  informative <- isTRUE(informative)
  if (informative && method == "mle") {
    stop("informative = TRUE is not available for method = \"mle\".")
  }
  if (model == "sample" && method == "mip") {
    stop("method = \"mip\" needs model = \"respondents\".")
  }
  fam <- .resp_family(family, control$n_gh)
  gauss <- fam$name == "gaussian" && inherits(fam$glm, "family") &&
    fam$glm$link == "identity"
  if (method == "mle" && !gauss) {
    stop("method = \"mle\" is implemented for the Gaussian model only.")
  }
  M <- as.integer(M)
  if (M < 1L) stop("`M` must be at least 1.")
  data <- as.data.frame(data)
  n <- nrow(data)

  # ---- model matrices on the full sample (NA rows kept) ----
  mf_o <- stats::model.frame(outcome, data, na.action = stats::na.pass)
  y_all <- stats::model.response(mf_o)
  if (is.factor(y_all) || is.character(y_all)) stop("The outcome must be numeric.")
  y_all <- as.numeric(y_all)
  X_all <- stats::model.matrix(attr(mf_o, "terms"), mf_o)
  rterms <- stats::delete.response(stats::terms(response))
  mf_v <- stats::model.frame(rterms, data, na.action = stats::na.pass)
  V_all <- stats::model.matrix(rterms, mf_v)
  if (!"(Intercept)" %in% colnames(V_all)) {
    stop("The response model must contain an intercept.")
  }
  if (nrow(X_all) != n || nrow(V_all) != n) {
    stop("Model matrices lost rows; check the formulas.")
  }

  R <- .get_var(resp, data, n, "resp")
  R <- if (is.null(R)) !is.na(y_all) else as.logical(R)
  if (anyNA(R)) stop("The response indicator contains NA.")
  if (!any(R)) stop("No respondents.")
  w_all <- if (is.null(svy)) .get_var(weights, data, n, "weights") else svy$w
  w_all <- if (is.null(w_all)) rep(1, n) else as.numeric(w_all)
  ok <- stats::complete.cases(X_all[R, , drop = FALSE], V_all[R, , drop = FALSE]) &
    !is.na(y_all[R]) & !is.na(w_all[R])
  if (!all(ok)) stop("Respondents must have complete outcome, covariates and weights.")
  if (any(w_all <= 0 | is.infinite(w_all), na.rm = TRUE)) {
    stop("Sampling weights must be positive and finite; drop units with ",
         "zero weight.")
  }

  # ---- complex design ----
  des <- svy$des
  if (!is.null(strata) || !is.null(cluster)) {
    des <- .des_psu(.get_var(strata, data, n, "strata"),
                    .get_var(cluster, data, n, "cluster"), n)
  }

  # ---- collinearity ----
  xa <- .drop_aliased(X_all, R, "outcome model")
  va <- .drop_aliased(V_all, R, "response model")
  nmX <- colnames(X_all)
  nmV <- colnames(V_all)
  X_all <- xa$M
  V_all <- va$M

  # ---- calibration formula ----
  xlev_o <- stats::.getXlevels(attr(mf_o, "terms"), mf_o)
  xlev_v <- stats::.getXlevels(rterms, mf_v)
  ct <- C_all <- xlev_c <- NULL
  if (!is.null(calib)) {
    ct <- stats::delete.response(stats::terms(calib))
    mf_c <- stats::model.frame(ct, data, na.action = stats::na.pass)
    xlev_c <- stats::.getXlevels(ct, mf_c)
    C_all <- stats::model.matrix(ct, mf_c)
  }

  # ---- totals ----
  xl <- c(xlev_o, xlev_v, xlev_c)
  tt <- .collect_totals(pop_totals,
                        c(list(stats::delete.response(attr(mf_o, "terms")), rterms),
                          if (!is.null(ct)) list(ct)),
                        xl[!duplicated(names(xl))], cbind(V_all, X_all, C_all), w_all)
  own <- tt$own
  if (is.null(tt)) {
    if (method %in% c("calibration", "chang_kott")) {
      stop("`totals` are required for method = \"", method, "\".")
    }
    if (anyNA(w_all)) stop("Provide totals = c(\"(Intercept)\" = N).")
    tt <- list(tot = c("(Intercept)" = sum(w_all)))
    own <- "(Intercept)"
    message("N taken as the sum of sampling weights.")
  }
  pop_totals <- tt$tot
  if (!"(Intercept)" %in% names(pop_totals)) {
    stop("`totals` must contain \"(Intercept)\" = N.")
  }
  if (length(own) && anyNA(w_all)) {
    stop("Totals of the sample need the weights of all units.")
  }
  if (auto_s && is.null(des) && is.null(weights)) {
    sampling <- "wr"
    message("No weights or design: standard errors refer to a much larger ",
            "population (sampling = \"wr\"). For the mean of the sample itself use ",
            "sampling = \"fixed\".")
  }
  if (sampling == "wr" && !is.null(des)) {
    stop("sampling = \"wr\" is for designs without strata and clusters; with a ",
         "design, leave out the finite population correction instead.")
  }
  N <- unname(pop_totals["(Intercept)"])
  if (sum(w_all[R]) >= N) {
    stop("The respondents' sampling weights sum to at least N; response ",
         "probabilities below 1 cannot reproduce N.")
  }

  d <- list(X = X_all[R, , drop = FALSE], V = V_all[R, , drop = FALSE],
            y = y_all[R], w = w_all[R], rows = which(R),
            P = ncol(X_all), Q = ncol(V_all), N = N, method = method,
            model = model, link = .make_link(link),
            gh = .gh_normal(control$n_gh), gl = .gl_rule(control$n_gl),
            g = if (is.null(target)) identity else match.fun(target), el = el)
  if (informative) d$m <- d$w
  d$own <- if (length(own)) own
  d$TV <- tt$V
  if (sampling == "wr") d$u <- 0
  if (is.null(des) && sampling != "poisson") {    # NA: estimated in .ck_vmat()
    d$Bbb <- if (anyNA(w_all) || all(R)) NA_real_ else sum(.bfac(w_all, d))
  }
  d$D <- fam$D
  d$dnames <- fam$dnames
  if (model == "respondents" || !gauss) {        # d$fam = NULL: own code
    d$fam <- fam
    fam$check(d$y)
  }
  if (length(d$y) <= d$P + d$D + d$Q) stop("Too few respondents for the model.")
  sy <- stats::sd(d$y)
  if (!is.finite(sy) || sy == 0) stop("The outcome is constant among respondents.")
  tyc <- function(M) 1 / pmax(sqrt(colMeans(M^2)), 1e-300)
  d$typ <- c(tyc(d$X) * if (is.null(d$fam)) sy else 1, rep(1, d$D),
             tyc(d$V), 1 / sqrt(mean(d$y^2)))

  # ---- calibration variables: every column with a known total ----
  if (!is.null(calib)) {
    miss <- setdiff(colnames(C_all), names(pop_totals))
    if (length(miss)) stop("Missing totals for calibration variables: ",
                           paste(miss, collapse = ", "))
  } else {
    all_m <- cbind(V_all, X_all)
    cn <- intersect(union(colnames(V_all), colnames(X_all)), names(pop_totals))
    C_all <- all_m[, match(cn, colnames(all_m)), drop = FALSE]
  }
  if (anyNA(C_all[R, ])) stop("Calibration variables missing for respondents.")
  dep <- .aliased(C_all[R, , drop = FALSE])       # redundant, kept out silently
  C_all <- C_all[, setdiff(colnames(C_all), dep), drop = FALSE]
  cal <- list(C = C_all[R, , drop = FALSE], tot = unname(pop_totals[colnames(C_all)]))
  colnames(cal$C) <- colnames(C_all)

  if (method == "calibration") {
    vn <- colnames(V_all)
    miss <- setdiff(vn, names(pop_totals))
    if (length(miss)) {
      stop("method = \"calibration\" needs totals of all response-model ",
           "columns; missing: ", paste(miss, collapse = ", "),
           ". Consider method = \"chang_kott\".")
    }
    xt <- setdiff(intersect(colnames(X_all), names(pop_totals)), "(Intercept)")
    d$Vtot <- unname(pop_totals[vn])
    d$xt_idx <- match(xt, colnames(X_all))
    d$Xt_tot <- unname(pop_totals[xt])
    d$xt_names <- xt
    Z <- cbind(d$V, d$X[, d$xt_idx, drop = FALSE])
    if (!length(xt) || ncol(Z) - length(.aliased(Z)) <= d$Q) {
      stop("No outcome-model covariate with a known total outside the response ",
           "model: constraint (18b) is then a linear combination of (18a) and ",
           "gamma_y is not identified by the calibration equations.")
    }
    .check_totals(Z, unname(pop_totals[colnames(Z)]), N)
  } else if (method == "chang_kott") {
    if (ncol(C_all) < d$Q + 1L) {
      stop("Chang-Kott needs at least dim(gamma) = ", d$Q + 1L,
           " linearly independent calibration variables; got ", ncol(C_all),
           ". At least one must be outside the response model, otherwise ",
           "gamma_y is not identified.")
    }
    d$Cmat <- cal$C
    d$Ctot <- cal$tot
    d$c_names <- colnames(C_all)
    .check_totals(d$Cmat, d$Ctot, N)
  } else if (method == "mip") {
    Z <- cbind(d$V, d$X)
    if (ncol(Z) - length(.aliased(Z)) <= d$Q) {
      stop("The outcome model has no covariate outside the response model: ",
           "gamma_y is identified only through the functional form.")
    }
  }

  # ---- nonrespondents ----
  np0 <- d$P + d$D + d$Q + 1L
  nr <- list(n = sum(!R), rows = which(!R),
             X = X_all[!R, , drop = FALSE], V = V_all[!R, , drop = FALSE],
             w = w_all[!R])
  nr$cov_obs <- nr$n > 0L && all(stats::complete.cases(nr$X, nr$V))
  nr$w_obs <- nr$n > 0L && !anyNA(nr$w)
  nr$C <- if (nr$n > 0L && !anyNA(C_all[!R, ])) C_all[!R, , drop = FALSE] else NULL
  nr$Co <- if (nr$n > 0L && length(own)) {
    Co <- C_all[!R, , drop = FALSE]
    Co[, !colnames(Co) %in% own] <- 0
    if (!anyNA(Co)) Co
  }
  if (length(own) && nr$n > 0L && method != "mip" &&
      (is.null(nr$Co) || (method == "calibration" &&
                            is.null(.cal_own0(numeric(np0), d, nr)))) &&
      (el || !is.null(des))) {
    stop("Totals of the sample need the covariates of all sampled units ",
         if (el) "for method = \"el\"." else "with a survey design.")
  }
  if (method == "mip") {
    if (!nr$cov_obs) {
      stop("method = \"mip\" needs the covariates of all nonrespondents; ",
           "with population totals only, use method = \"chang_kott\".")
    }
    d$X0 <- nr$X
    d$V0 <- nr$V
    if (informative) {
      if (nr$n && !nr$w_obs) {
        stop("method = \"mip\" with informative = TRUE needs the sampling ",
             "weights of the nonrespondents.")
      }
      d$m0 <- nr$w
    }
  }

  if (!is.null(delta)) {
    if (method == "mle") stop("`delta` is not available for method = \"mle\".")
    d$dX <- .delta_x(delta, d)
  }

  # ---- starting values and fit ----
  np <- d$P + d$D + d$Q + 1L
  if (is.null(start)) {
    ols <- stats::lm.fit(d$X, d$y)
    th <- if (is.null(d$fam)) {
      c(ols$coefficients, log(sqrt(sum(ols$residuals^2) / (length(d$y) - d$P))))
    } else if (model == "sample") {
      f0 <- d$fam$fit(d$X, d$y, d$m)
      if (f0$separation) stop("Separation in the outcome model.")
      f0$phi
    } else numeric(d$P + d$D)                    # fitted in .fit_core()
    rr <- min(max(sum(d$w) / N, 0.01), 0.99)
    if (method == "mip") {
      rr <- if (informative) sum(w_all[R]) / sum(w_all) else mean(R)
    }
    start <- c(th, d$link$linkfun(rr) - .mean_off(d), rep(0, d$Q - 1L), 0)
  }
  if (method == "mle") {
    # Sign of gamma_y from the calibration equations, when totals allow: for the
    # logit link the respondents' likelihood is the same for both signs.
    dc <- d
    dc$method <- "chang_kott"
    dc$Cmat <- cal$C
    dc$Ctot <- cal$tot
    if (ncol(cal$C) > d$Q) {
      s0 <- .fit_core(dc, control, unname(start))
      if (s0$converged) {
        start <- s0$xi
        d$sign_gy <- sign(s0$xi[length(s0$xi)])
      }
    }
    message("method = \"mle\" is provided for diagnosis only: the respondents' ",
            "likelihood is multimodal in gamma_y",
            if (link == "logit") paste0(", and its value is identical for ",
              "gamma_y and -gamma_y"), ".")
  }
  if (length(start) != np) stop("start must have length ", np, ".")
  start <- unname(start)
  fit <- .fit_core(d, control, start)
  xi <- fit$xi

  ynm <- paste(deparse(stats::formula(outcome)[[2L]]), collapse = "")
  nm <- c(colnames(X_all), d$dnames, paste0("resp:", colnames(V_all)),
          paste0("resp:", ynm))
  out <- list(call = cl, method = label, model = model, link = link,
              family = fam$glm,
              target = target, imputation = imputation, M = M,
              converged = isTRUE(fit$converged), iterations = fit$iterations,
              n = n, r = sum(R), N = N, ynm = ynm, delta = delta,
              names = list(xi = nm, X = nmX, V = nmV),
              aliased = list(outcome = xa$aliased, response = va$aliased),
              d = d, nr = nr, cal = cal, design = des, control = control,
              pop_totals = pop_totals, totals_from = .totals_from(pop_totals, d),
              sampling = sampling,
              informative = informative,
              terms = list(outcome = stats::delete.response(attr(mf_o, "terms")),
                           response = rterms,
                           xlev_o = xlev_o, xlev_v = xlev_v),
              full = list(X = X_all, V = V_all, C = C_all, w = w_all, R = R))
  class(out) <- "ps_nmar"

  .finish_fit(out, fit, seed)
}
