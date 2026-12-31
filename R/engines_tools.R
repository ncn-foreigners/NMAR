# Results of nmar() as input of ps_*() -------------------------------------
#
# The functions ps_*() in core_*.R work on objects of class "ps_nmar". .as_ps() makes
# one from a result of nmar(). It differs from a fit of the internal ps_nmar():
#   engine       "calib", "el", "exptilt", "selection" (estimator "calibration"),
#                "likelihood" or "heckman" (the other estimators of method_selection());
#   estimates,   have one element, `mean`: the mean that nmar() reports, not the three
#   se           means Y1, Y2 and Y3;
#   refits       use the equations of the engine: .tool_solve() for the parameters,
#                .tool_means() for the mean, .tool_finish() for both with variances.
# The outcome is always d$y and its coefficient the last parameter. For "calib" and
# "el" there is no outcome model (P = D = 0); d$X then has the calibration variables,
# because direct effects on response (d$dX) are defined for columns of d$X.

.tool_engines <- list(
  response = c("calib", "el", "exptilt", "selection"),
  first = c("calib", "el", "exptilt", "selection", "likelihood"),
  outcome = c("exptilt", "selection"),
  draws = c("exptilt", "selection", "likelihood", "heckman"),
  all = c("calib", "el", "exptilt", "selection", "likelihood", "heckman"))

.engine_label <- function(e) {
  c(calib = "method_calib()", el = "method_el()", exptilt = "method_exptilt()",
    selection = "method_selection(estimator = \"calibration\")",
    likelihood = "method_selection(estimator = \"likelihood\")",
    heckman = "method_selection(estimator = \"heckman\")",
    exptilt_categorical = "method_exptilt_categorical()", multibc = "method_multibc()",
    multirobust = "method_multirobust()", semiparametric = "method_semiparametric()")[e]
}

# Name of the engine as in .tool_engines, NA for engines without a fit of fit.R.
.engine_of <- function(object) {
  if (inherits(object, "nmar_result_el")) return("el")
  f <- object$extra$fit
  if (!inherits(f, "nmar_fit")) return(NA_character_)
  if (f$method == "selection" && f$estimator != "calibration") f$estimator else f$method
}

# `tool`: name of the function for messages; `engines`: those it can be used with.
.as_ps <- function(object, tool, engines) {
  if (inherits(object, "ps_nmar")) return(object)
  if (!inherits(object, "nmar_result")) {
    stop("`object` must be a result of nmar().", call. = FALSE)
  }
  e <- .engine_of(object)
  if (!e %in% engines) {
    stop(tool, " ", if (!"calib" %in% engines) "needs an outcome model. It ",
         "works with results of ", paste(.engine_label(engines), collapse = ", "),
         ", not of ", if (is.na(e)) "this method" else .engine_label(e), ".",
         call. = FALSE)
  }
  fit <- object$extra$fit
  if (is.null(fit)) {
    stop("nmar() has no estimate: ", object$diagnostics$message, ".", call. = FALSE)
  }
  if (identical(fit$options$expectation, "fractional")) {
    stop(tool, " needs method_exptilt(expectation = \"quadrature\"): the fractional weights ",
         "give no distribution for nonrespondents and no analytic variances.", call. = FALSE)
  }
  x <- fit$input
  if (isTRUE(object$weights_info$trimmed_fraction > 0)) {
    warning("The weights were trimmed by `trim_cap`. ", tool, " describes the estimate ",
            "without trimming.", call. = FALSE)
  }
  des <- x$des
  if (is.null(des) && !is.null(object$sample$design)) {  # method_el() without variance
    des <- .read_design(object$sample$design)$des
  }
  o <- switch(e, calib = , el = .ps_calib(fit, x, e), exptilt = .ps_tilt(fit, x),
              selection = .ps_selection(fit, x), .ps_likelihood(fit, x, e))
  d <- o$d
  ynm <- object$estimate_name
  vn <- colnames(d$V)
  nm <- c(if (d$P) colnames(d$X), o$disp, paste0("resp:", c(vn, ynm)))
  out <- c(o, list(
    engine = e, method = d$method, model = d$model, link = d$link$name, n = x$n,
    r = sum(x$R), N = d$N, N_hat = .N_hat(d, o$nr), ynm = ynm, delta = NULL,
    names = list(xi = nm, X = colnames(d$X), V = vn), design = des,
    control = fit$control, sampling = "fixed", informative = !is.null(d$m),
    imputation = "mean", M = 1L, data = x$data, variance = x$variance,
    converged = isTRUE(object$converged)))
  class(out) <- "ps_nmar"
  if (!out$converged) {
    out$xi <- stats::setNames(rep(NA_real_, length(nm)), nm)
    out$estimates <- out$se <- c(mean = NA_real_)
    return(out)
  }
  names(out$xi) <- nm
  if (e %in% c("likelihood", "heckman")) {
    out$estimates <- c(mean = object$y_hat)
    out$se <- c(mean = object$se)
    p <- length(nm)
    out$vcov <- matrix(NA_real_, p, p, dimnames = list(nm, nm))
    g <- c(vn, setdiff(x$u_names, vn))
    if (e == "likelihood" && !is.null(fit$vcov)) {
      ig <- .idx_gamma(d)
      out$vcov[ig, ig] <- fit$vcov[g, g]
    }
    out$p_obs <- .p_obs(unname(out$xi), d)
    return(out)
  }
  .tool_finish(out, list(xi = unname(out$xi), converged = TRUE))
}

# Nonrespondents as the tools use them: C, all calibration variables if they are
# observed; Co, those whose totals come from the sample, zero in other columns.
.ps_nr <- function(nr, C0, own) {
  nr$C <- if (nr$n && !anyNA(C0)) C0
  nr$Co <- if (nr$n && length(own)) {
    C0[, !colnames(C0) %in% own] <- 0
    if (!anyNA(C0)) C0
  }
  nr
}

.ps_full <- function(x, X, V, C) list(X = X, V = V, C = C, w = x$w, R = x$R)

.ps_calib <- function(fit, x, engine) {
  q <- ncol(x$U)
  jy <- if (engine == "el") match(x$y_name, x$u_names) else
    which(attr(x$U, "assign") == 1L)
  if (length(jy) != 1L || is.na(jy)) {
    stop("The outcome must be one column of the response model.", call. = FALSE)
  }
  k <- c(setdiff(seq_len(q), jy), jy)
  x$U <- x$U[, k, drop = FALSE]
  o <- .calib_design(x)
  d <- o$d
  R <- x$R
  d$X <- x$C[R, , drop = FALSE]
  d$g <- identity
  if (ncol(d$Cmat) == q) {
    d$M <- diag(q)
  } else if (engine == "el") {
    d$el <- TRUE
    d$el_n0 <- fit$d$el_n0
  } else if (!is.null(fit$d$M)) {
    d$M <- fit$d$M[k, , drop = FALSE]
  }
  nr <- .ps_nr(o$nr, x$C[!R, , drop = FALSE], d$own)
  nr$X <- x$C[!R, , drop = FALSE]
  list(d = d, nr = nr, xi = unname(fit$coefficients[k]), cal = list(C = d$Cmat, tot = d$Ctot),
       pop_totals = x$tot, full = .ps_full(x, x$C, NULL, x$C))
}

# Outcome and response model of all units, and what predict() needs for new data.
.ps_terms <- function(x) {
  list(outcome = stats::delete.response(x$o_frame$terms), response = x$v_frame$terms,
       xlev_o = x$o_frame$xlev, xlev_v = x$v_frame$xlev)
}

.ps_tilt <- function(fit, x) {
  d <- fit$d
  d$typ <- c(1 / pmax(sqrt(colMeans(d$X^2)), 1e-300), rep(1, d$D), d$typ)
  list(d = d, nr = fit$nr, xi = fit$xi, disp = d$fam$dnames, family = d$fam$glm,
       cal = list(C = matrix(1, length(d$y), 1L, dimnames = list(NULL, "(Intercept)")),
                  tot = d$N),
       pop_totals = c("(Intercept)" = d$N), terms = .ps_terms(x),
       full = .ps_full(x, x$X, x$V, NULL), by_model = fit$options$score == "likelihood")
}

.ps_selection <- function(fit, x) {
  d <- fit$d
  list(d = d, nr = .ps_nr(fit$nr, x$C[!x$R, , drop = FALSE], d$own), xi = fit$xi,
       disp = d$dnames, family = .resp_family(x$family, 5L)$glm,
       which = if (length(fit$y_mean)) substr(fit$y_mean, 1L, 2L),
       cal = list(C = x$C[x$R, , drop = FALSE], tot = unname(x$tot)), pop_totals = x$tot,
       terms = .ps_terms(x), full = .ps_full(x, x$X, x$V, x$C))
}

# The likelihood is maximised with orthogonal columns. Here the covariates and the
# coefficients are those of the formulas. In Heckman's model the response predictor
# given the outcome is v'g + gamma_y (y - x'beta): x is added to v.
.ps_likelihood <- function(fit, x, engine) {
  o <- .sel_lik_design(x, fit$control, isTRUE(!is.null(fit$d$m)), engine == "heckman")
  d <- o$d
  d$fam <- fit$d$fam %||% d$fam
  yn <- setdiff(x$u_names, colnames(x$V))
  xi <- NULL
  if (isTRUE(fit$converged)) {
    b <- unname(fit$outcome$coefficients)
    g <- unname(fit$coefficients[c(colnames(x$V), yn)])
    gy <- g[length(g)]
    xi <- c(b, g[-length(g)], if (engine == "heckman") -gy * b[seq_len(d$P)], gy)
  }
  V <- if (engine == "heckman") cbind(x$V, x$X) else x$V
  list(d = d, nr = o$nr, xi = xi, disp = d$dnames, family = d$fam$glm,
       cal = list(C = matrix(1, length(d$y), 1L, dimnames = list(NULL, "(Intercept)")),
                  tot = d$N),
       pop_totals = c("(Intercept)" = d$N), terms = .ps_terms(x),
       heckman = engine == "heckman", full = .ps_full(x, x$X, V, NULL))
}

# ---- Refits ---------------------------------------------------------------

# Solution of the equations of the fit for the design `d` (changed data or direct
# effects), from the parameters `start`. An error in the solver is no solution.
.tool_solve <- function(object, d, start) {
  ctl <- object$control
  no <- list(xi = start, converged = FALSE)
  one <- function() {
    e <- object$engine
    if (is.null(e) || e == "selection") return(.fit_core(d, ctl, start))
    s <- if (e == "exptilt") {
      f <- d$fam$fit(d$X, d$y, d$m)
      if (!f$conv) return(no)
      start[.idx_theta(d)] <- f$phi
      if (.is_mk(d)) .gamma_mk(start, d, ctl) else .gamma_mip(start, d, ctl)
    } else if (isTRUE(d$el)) {
      s <- .gamma_el(start, d, ctl)
      if (s$conv) s else .gamma_el(.gamma_ck(start, d, ctl)$xi, d, ctl)
    } else if (!is.null(d$M)) {
      .gamma_reduced(start, d, ctl)
    } else .gamma_ck(start, d, ctl)
    list(xi = s$xi, converged = s$conv)
  }
  tryCatch(one(), error = function(e) no)
}

# Means at `xi`, without the draws of imputation: Y1, Y2 and Y3 for ps_nmar(), one for
# engines.
.tool_means <- function(object, xi, d, nr) {
  e <- object$engine
  if (is.null(e)) return(.estimators(xi, d, nr, "mean")[1:3])
  c(mean = if (e == "selection") {
    .estimators(xi, d, nr, "mean")[[object$which]]
  } else if (e != "exptilt") {
    a <- .a_obs(xi, d) * .el_k(xi, d)
    sum(a * d$y) / sum(a)
  } else if (!.is_mk(d)) {
    (sum(d$w * d$y) + sum(nr$w * .mom_Rc(xi, d, nr$X, nr$V)$m0)) / d$N
  } else .row_mk(xi, d, nr)$est)
}

# Estimates and variances at the solution `s` of .tool_solve(); .finish_fit() for
# engines. Warnings about the models were given by nmar().
.tool_finish <- function(o, s) {
  nm <- o$names$xi
  d <- o$d
  nr <- o$nr
  o$converged <- isTRUE(s$converged)
  o$xi <- stats::setNames(if (o$converged) s$xi else rep(NA_real_, length(nm)), nm)
  o$estimates <- o$se <- c(mean = NA_real_)
  o$vcov <- o$p_obs <- o$parts <- NULL
  if (!o$converged) return(o)
  xi <- unname(s$xi)
  o$p_obs <- .p_obs(xi, d)
  if (isTRUE(d$el)) o$cal_factor <- .el_k(xi, d)
  suppressWarnings(if (o$engine == "selection") {
    f <- .finish_fit(list(d = d, nr = nr, names = o$names, ynm = o$ynm, imputation = "mean",
                          M = 1L, design = o$design, sampling = "fixed"), s)
    o$estimates[] <- f$estimates[[o$which]]
    o$se[] <- f$se[[match(o$which, c("Y1", "Y2", "Y3"))]]
    o$informative_test <- f$informative_test
    P <- .sand_parts(xi, d, nr, o$design)
  } else if (o$engine == "exptilt") {
    f <- .tilt_result(list(d = d, nr = nr, xi = xi, coefficients = xi[.idx_gamma(d)]),
                      seq_len(d$Q + 1L), list(y_name = o$ynm, des = o$design))
    o$estimates[] <- f$mean_y
    if (!is.null(f$parts)) o$se[] <- sqrt(max(f$var_y, 0))
    o$informative_test <- f$informative_test
    P <- f$parts
  } else {
    P <- .sand_parts(xi, d, nr, o$design)
    m <- .mean_el(list(coefficients = xi, d = d, nr = nr, parts = P,
                       weights = .a_obs(xi, d) * (o$cal_factor %||% 1),
                       input = list(des = o$design)), cbind(d$y))
    o$estimates[] <- m$est
    o$se[] <- m$se
  })
  if (is.null(P)) return(o)
  V <- P$Ai %*% P$B %*% t(P$Ai)
  if (!is.null(P$Vt)) V <- V + P$dT %*% P$Vt %*% t(P$dT)
  dimnames(V) <- list(nm, nm)
  o$vcov <- V
  o$parts <- P
  o
}

# Row of the reported mean for .row_var(), and the number `origin` that was subtracted
# from the outcome in it.
.tool_row <- function(o) {
  d <- o$d
  nr <- o$nr
  xi <- unname(o$xi)
  m <- o$estimates[["mean"]]
  if (o$engine == "exptilt" && .is_mk(d)) return(c(.row_mk(xi, d, nr), origin = 0))
  if (o$engine %in% c("exptilt", "selection")) {
    k <- o$which %||% "Y2"
    r <- .mean_rows(xi, d, nr, o$parts)$rows[[k]]
    return(c(r, origin = if (k == "Y1" && o$parts$own_N) m else 0))
  }
  d$g <- function(y) y - m
  r <- .row_Y1(xi, d, nr, o$parts$a)
  r$est <- 0
  c(r, origin = m)
}

# Names of the estimates in the results of the tools.
.est_names <- function(object) if (is.null(object$engine)) c("Y1", "Y2", "Y3") else "mean"

# Rows of the data for the rows that the fit uses: units with weight zero are left out.
.data_rows <- function(object, i) {
  k <- object$design$keep
  if (is.null(object$engine) || is.null(k)) i else k[i]
}
.data_size <- function(object) {
  if (is.null(object$engine)) object$n else object$design$n_all %||% object$n
}

# ---- Methods for results of nmar() ---------------------------------------

#' Predicted values and residuals for NMAR results
#'
#' Expected values of the outcome and response probabilities given the covariates, and
#' residuals of respondents, for methods with an outcome model:
#' \code{\link{method_exptilt}} and \code{\link{method_selection}}.
#'
#' @details
#' The response model contains the outcome. Given the covariates only, the response
#' probability is its mean over the distribution of the outcome
#' (\code{type = "response"}). \code{fitted()} gives the probabilities of respondents
#' given their outcome as well.
#'
#' The expected values of nonrespondents rest on the outcome model and the response
#' model. No data can show whether they are right. See \code{\link{nmar_gof}} for the part
#' that can be checked, the distribution among respondents.
#'
#' The outcome is on the scale of the model: if the formula has \code{log(y)}, these are
#' values of \code{log(y)}.
#'
#' @param object Result of \code{\link{nmar}} with \code{method_exptilt()} or
#'   \code{method_selection()}.
#' @param newdata Data frame with the covariates of both models. By default the data of
#'   the fit.
#' @param type For \code{predict()} the expected value of the outcome of
#'   \code{"nonrespondents"}, of \code{"respondents"} or of all units
#'   (\code{"population"}), or the probability of \code{"response"}. For
#'   \code{residuals()} \code{"response"}, the outcome minus its expected value among
#'   respondents, or \code{"pit"}, the distribution function among respondents at the
#'   outcome. The latter are uniform on (0, 1) if the model of a continuous outcome is
#'   correct.
#' @param ... Ignored.
#' @return A numeric vector. \code{predict()}: one value per row of the data, \code{NA}
#'   if covariates are missing or the unit has weight zero. \code{residuals()}: one value
#'   per respondent, named by the row of the data.
#' @seealso \code{\link{nmar_impute}} for random values instead of expected values
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(500), x2 = rnorm(500))
#' d$y <- 1 + d$x1 + d$x2 + rnorm(500)
#' d$y[runif(500) > plogis(1.5 - 0.5 * d$y)] <- NA
#' fit <- nmar(y ~ x1 + x2 | x2, d, method = method_exptilt())
#' head(cbind(d, predicted = predict(fit), p = predict(fit, type = "response")))
#' predict(fit, data.frame(x1 = 0:1, x2 = 0))
#' hist(residuals(fit, "pit"))
#' @keywords result_param
#' @export
predict.nmar_result_method <- function(object, newdata = NULL,
                                       type = c("nonrespondents", "respondents",
                                                "population", "response"), ...) {
  o <- .as_ps(object, "predict()", .tool_engines$draws)
  p <- predict.ps_nmar(o, newdata, type = match.arg(type))
  if (!is.null(newdata)) return(p)
  out <- rep(NA_real_, .data_size(o))
  out[.data_rows(o, seq_len(o$n))] <- p
  out
}

#' @rdname predict.nmar_result_method
#' @export
residuals.nmar_result_method <- function(object, type = c("response", "pit"), ...) {
  o <- .as_ps(object, "residuals()", .tool_engines$draws)
  r <- residuals.ps_nmar(o, match.arg(type))
  stats::setNames(r, .data_rows(o, o$d$rows))
}
