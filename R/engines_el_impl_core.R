# Estimation for method_el() -----------------------------------------------
#
# el.data.frame() and el.survey.design() prepare the design matrices; the estimator
# and its standard error are in method_el.R.

# inputs: result of el_prepare_inputs(). means: means of the auxiliary columns.
# own: names of the columns whose means come from the sample. args: options of the
# engine. weights: NULL for data frames.
el_estimator_core <- function(inputs, means, own, weights, args) {
  say <- create_verboser(args$trace_level)
  x <- el_model_input(inputs, means, own, weights, args)
  z <- el_check_auxiliary_inconsistency_matrix(
    inputs$aux_design_full[inputs$respondent_mask, , drop = FALSE],
    if (length(setdiff(names(means), own))) means)
  thr <- getOption("nmar.el_aux_z_threshold", 8)
  if (!is.numeric(thr) || length(thr) != 1L || !is.finite(thr) || thr <= 0) thr <- 8
  if (is.finite(z$max_z) && z$max_z > thr) {
    warning(sprintf(paste0("Auxiliary means appear far from respondents' support ",
                           "(max |z| = %.2f, threshold = %.2f). Proceeding; see ",
                           "diagnostics."), z$max_z, thr), call. = FALSE)
  }
  diag <- list(label = "empirical likelihood", link = args$family$name,
               instruments = setdiff(colnames(x$C), c("(Intercept)", x$u_names)),
               respondents_mean = stats::weighted.mean(x$y, x$w[x$R]),
               auxiliary_means = means,
               auxiliary_inconsistency_max_z = z$max_z,
               auxiliary_inconsistency_cols = z$cols)
  out <- list(x = x, converged = FALSE, y_hat = NA_real_, se = NA_real_)
  fail <- function(message) {
    if (args$on_failure == "error") {
      stop("Empirical likelihood solver failed to converge: ", message,
           ". Use on_failure = \"return\" to get a result with NA instead.", call. = FALSE)
    }
    warning("No empirical likelihood estimate: ", message, call. = FALSE)
    out$diagnostics <- c(diag, list(message = message, identified = if (x$short) FALSE))
    out
  }
  say(sprintf("Empirical likelihood: %d respondents of %d units, %d totals, %d response parameters",
              sum(x$R), x$n, ncol(x$C), ncol(x$U)), level = 1, type = "step")
  if (!is.null(x$problem)) return(fail(x$problem))
  ctl <- el_control(args$control)
  ctl$start <- el_start(args$start, x$u_names)
  f <- .fit_el(x, ctl)
  .trace_fit(say, c(list(input = x, control = ctl), f))
  out$fit <- c(list(input = x, control = ctl), f)    # nmar_weak_ci() needs no solution
  if (!f$converged) return(fail(paste0("the equations have no ",
    "solution, or more iterations are needed: control = list(maxit = 500)")))
  fit <- out$fit

  # Trimming acts on weights that sum to the respondents' sampling weights.
  wr <- x$w[x$R]
  mass <- unname(fit$weights) * sum(wr) / x$N
  tr <- trim_weights(mass, args$trim_cap)
  trimmed <- tr$trimmed_fraction > 0
  if (trimmed && abs(sum(tr$weights) / sum(mass) - 1) > 0.05) {
    warning(sprintf("Trimming changed the sum of the weights by %.1f%%: trim_cap is too small.",
                    100 * abs(sum(tr$weights) / sum(mass) - 1)), call. = FALSE)
  }
  share <- sort(tr$weights / sum(tr$weights), decreasing = TRUE)
  p <- unname(wr / (fit$weights / (fit$cal_factor %||% 1)))
  h <- colSums(x$C[x$R, , drop = FALSE] * fit$weights) - x$tot
  size <- colSums(abs(x$C[x$R, , drop = FALSE]) * fit$weights)
  out$converged <- TRUE
  out$y_hat <- sum(tr$weights * x$y) / sum(tr$weights)
  out$weights <- tr$weights
  out$coefficients <- fit$coefficients
  out$nuisance <- list(W_hat = sum(mass * p) / sum(mass))
  out$fitted_values <- p
  out$diagnostics <- c(diag, list(
    identified = TRUE, message = NA_character_, solver_iterations = fit$iterations,
    max_equation_residual = max(abs(h) / pmax(size, 1e-300)),
    constraint_sum_aux = h[-1L] / x$N, trimmed_fraction = tr$trimmed_fraction,
    weight_max_share = share[1L], weight_top5_share = sum(utils::head(share, 5L)),
    weight_ess = sum(tr$weights)^2 / sum(tr$weights^2), roots = fit$roots,
    test = if (ncol(x$C) > ncol(x$U)) .calib_test(fit)))
  if (args$variance_method == "bootstrap") {
    if (!is.null(x$TV)) {
      warning("The bootstrap takes the auxiliary means of the other survey as known. ",
              "Use variance_method = \"linearization\".", call. = FALSE)
    }
    b <- el_bootstrap(out$y_hat, inputs$analysis_data, args)
    out$se <- b$se
    out$se_message <- b$message
  } else if (args$variance_method == "linearization") {
    out$vcov <- fit$vcov
    if (trimmed) {
      warning("There is no analytic standard error for trimmed weights. Use ",
              "variance_method = \"bootstrap\".", call. = FALSE)
    } else {
      out$se <- .mean_el(fit, cbind(x$y))$se
    }
  }
  out
}

# Input of the methods in method_*.R, see .fit_input(). Auxiliary columns are
# centred at their means, so their totals are zero whatever the population size.
# `problem` says why there can be no solution, `short` that there are fewer totals
# than parameters.
el_model_input <- function(inputs, means, own, weights, args) {
  R <- inputs$respondent_mask
  w <- weights %||% rep(1, length(R))
  U <- inputs$missingness_design
  A <- inputs$aux_design_full
  C <- cbind("(Intercept)" = rep(1, length(R)),
             if (ncol(A)) sweep(A, 2L, means[colnames(A)]))
  tot <- stats::setNames(c(inputs$N_pop, numeric(ncol(A))), colnames(C))
  if (is.null(args$n_total)) own <- c("(Intercept)", own)
  des <- NULL
  se <- args$variance_method == "linearization"
  if (!is.null(weights) && se) des <- .read_design(inputs$analysis_data)$des
  keep <- w > 0                                  # zero: units outside a domain
  if (!all(keep)) {
    U <- U[keep[R], , drop = FALSE]
    C <- C[keep, , drop = FALSE]
    R <- R[keep]
    w <- w[keep]
  }
  x <- list(R = R, w = w, n = length(R), des = des, se = se,
            variance = if (is.null(weights)) "superpopulation" else "design",
            link = el_link(args$family), U = U, u_names = colnames(U),
            y = U[, inputs$outcome_expr], y_name = inputs$outcome_expr,
            N = inputs$N_pop, short = FALSE, data = el_data(inputs$analysis_data, keep))
  CR <- C[R, , drop = FALSE]
  dep <- .aliased(CR)
  k <- setdiff(colnames(C), dep)
  x$C <- C[, k, drop = FALSE]
  x$tot <- tot[k]
  x$own <- intersect(own, k)
  V <- attr(args$auxiliary_means, "vcov")
  if (!is.null(V)) dimnames(V) <- rep(list(.match_terms(rownames(V), colnames(A))), 2L)
  i <- setdiff(intersect(k, rownames(V)), own)
  if (length(i)) x$TV <- x$N^2 * V[i, i, drop = FALSE]
  x$short <- length(k) < ncol(U)
  x$problem <- if (length(a <- .aliased(U))) {
    paste0("linearly dependent terms in the response model: ", paste(a, collapse = ", "))
  } else if (x$short) {
    sprintf(paste0("the response model is not identified: %d response parameters, but ",
                   "only %d %s (independent auxiliary variables plus the response rate). ",
                   "Add auxiliary variables left of `|` that are not in the response model"),
            ncol(U), length(k), ngettext(length(k), "constraint", "constraints"))
  } else if (sum(w[R]) >= x$N) {
    "the respondents' weights sum to at least the population size"
  } else {
    tryCatch({
      .check_dependent(CR, tot, k, dep)
      .check_totals(sweep(CR[, k, drop = FALSE], 2L, c(0, means[k[-1L]]), "+"),
                    x$N * c(1, means[k[-1L]]), x$N)
      NULL
    }, error = conditionMessage)
  }
  x
}

# The data without the response indicator that el_prepare_inputs() adds.
el_data <- function(data, keep) {
  if (inherits(data, "survey.design")) data <- data$variables
  data[keep, !grepl("^\\.\\.nmar_delta\\.\\.", names(data)), drop = FALSE]
}

el_control <- function(control) {
  do.call(ps_control, control[intersect(names(control), names(formals(ps_control)))])
}

# Starting values of the response coefficients; those not given are 0.
el_start <- function(start, names) {
  b <- start$beta
  if (is.null(b)) return(NULL)
  if (is.null(names(b)) || !is.numeric(b) || !all(is.finite(b))) {
    stop("start$beta must be a named vector of finite numbers.", call. = FALSE)
  }
  out <- stats::setNames(numeric(length(names)), names)
  b <- b[names(b) %in% names]
  out[names(b)] <- b
  unname(out)
}

# Link functions of the core for a family object. Families other than logit, probit
# and cloglog need `linkinv` and `mu.eta`; `d2mu.deta2` is computed numerically if missing.
el_link <- function(family) {
  e <- c(-2, 0.3, 1)
  for (nm in c("logit", "probit", "cloglog")) {
    l <- .make_link(nm)
    if (identical(family$name, nm) && isTRUE(all.equal(family$linkinv(e), l$p(e)))) return(l)
  }
  p <- family$linkinv
  m <- family$mu.eta
  m2 <- family$d2mu.deta2 %||% function(e) (m(e + 1e-5) - m(e - 1e-5)) / 2e-5
  list(name = family$name, p = p, q = function(e) 1 - p(e), logp = function(e) log(p(e)),
       ip = function(e) 1 / p(e), r1 = function(e) m(e) / p(e),
       r0 = function(e) m(e) / (1 - p(e)),
       d1 = function(e) m2(e) / p(e) - (m(e) / p(e))^2,
       d0 = function(e) m2(e) / (1 - p(e)) + (m(e) / (1 - p(e)))^2,
       lo = function(e) log(1 - p(e)) - log(p(e)),
       linkfun = function(q) vapply(q, function(v)
         stats::uniroot(function(e) p(e) - v, c(-30, 30), extendInt = "upX",
                        tol = 1e-10)$root, 0))
}

# Every replicate is a new fit with the options as the user gave them.
el_bootstrap <- function(y_hat, data, args) {
  args$variance_method <- "none"
  args$control$multistart <- FALSE
  fun <- function(data, ...) do.call(el, c(list(data = data), args))
  tryCatch({
    b <- bootstrap_variance(data = data, estimator_func = fun, point_estimate = y_hat,
                            bootstrap_reps = args$bootstrap_reps)
    list(se = b$se, message = NA_character_)
  }, error = function(e) {
    warning("Bootstrap failed: ", conditionMessage(e), call. = FALSE)
    list(se = NA_real_, message = paste("Bootstrap failed:", conditionMessage(e)))
  })
}
