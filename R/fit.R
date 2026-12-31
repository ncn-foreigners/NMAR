# Fitting: input and dispatch to methods -----------------------------------
#
# Internal functions with the interface planned for version 1.0: the response
# model is written as it is, with the outcome on the right-hand side, e.g.
#   nmar_fit(responded ~ log(income) + age, data, calib = ~ age + region)
#   nmar_fit(responded ~ log(income) + age, data, method = "exptilt",
#            outcome = log(income) ~ age + region)
#
# Every method has its own file method_<name>.R with a function .method_<name>()
# that returns
#   label    name for print methods;
#   needs    any of "calib" and "outcome", the formulas it cannot do without;
#   fit      function(x, control, ...): x is the result of .fit_input(). Returns a
#            list with `coefficients` (response model, named as x$u_names),
#            `converged`, `vcov`, `weights` (w / p of respondents) and whatever the
#            method needs later; it is added to the fitted object;
#   mean     function(fit, Z): estimates and standard errors of the population
#            means of the columns of Z (rows: respondents), as list(est, se).
# Input that several methods share belongs to this file.

# A part of a formula as text, as terms() labels it: names that are not syntactic are
# in backticks, and the text is one line (deparse() breaks lines after 60 characters and
# indents the next one).
.dp <- function(e) paste(deparse(e, width.cutoff = 500L, backtick = TRUE), collapse = "")

# Infinite values would end in "NA/NaN/Inf in foreign function call".
.check_finite <- function(M, where = "") {
  bad <- colnames(M)[colSums(is.infinite(M)) > 0]
  if (length(bad)) stop("Infinite values in", where, ": ",
                        paste(unique(bad), collapse = ", "), ".", call. = FALSE)
}

.nmar_method <- function(method) {
  f <- get0(paste0(".method_", method), envir = environment(.nmar_method),
            mode = "function")
  if (is.null(f)) stop("Unknown method: ", method, ".", call. = FALSE)
  f()
}

nmar_fit <- function(formula, data, calib = NULL, outcome = NULL, totals = NULL,
                     weights = NULL, method = "calib",
                     link = c("logit", "probit", "cloglog"),
                     family = stats::gaussian(), variance = NULL,
                     control = ps_control(), ...) {
  cl <- match.call()
  link <- match.arg(link)
  meth <- .nmar_method(method)
  given <- c(calib = !is.null(calib), outcome = !is.null(outcome))
  miss <- meth$needs[!given[meth$needs]]
  if (length(miss)) stop("method = \"", method, "\" needs `", miss[1L], "`.",
                         call. = FALSE)
  x <- .fit_input(formula, data, calib, outcome, totals, weights, link, family,
                  variance)
  f <- meth$fit(x, control, ...)
  if (!f$converged) {
    warning("The equations of method \"", method, "\" were not solved; estimates ",
            "are NA. This can mean that the response model does not fit the data.",
            call. = FALSE)
    f$coefficients[] <- NA_real_
    f$weights <- rep(NA_real_, sum(x$R))
    f$vcov <- NULL
  }
  if (is.null(f$vcov)) {
    q <- length(f$coefficients)
    f$vcov <- matrix(NA_real_, q, q)
  }
  dimnames(f$vcov) <- rep(list(names(f$coefficients)), 2L)
  structure(c(list(call = cl, method = method, label = meth$label, input = x,
                   control = control), f), class = "nmar_fit")
}

# Means of the variables in `z` (one-sided formula) with standard errors.
fit_mean <- function(fit, z) {
  x <- fit$input
  mf <- stats::model.frame(z, x$data[x$R, , drop = FALSE], na.action = stats::na.pass)
  tm <- stats::terms(mf)
  attr(tm, "intercept") <- 0L
  # the mean of a logical variable is the share of TRUE, under the name of the variable
  for (j in which(vapply(mf, is.logical, TRUE))) mf[[j]] <- as.numeric(mf[[j]])
  Z <- stats::model.matrix(tm, mf)
  if (anyNA(Z)) stop("Missing values among respondents.", call. = FALSE)
  o <- if (fit$converged) .nmar_method(fit$method)$mean(fit, Z) else
    list(est = rep(NA_real_, ncol(Z)), se = rep(NA_real_, ncol(Z)))
  data.frame(mean = unname(o$est), se = unname(o$se), row.names = colnames(Z))
}

# Returns a list with
#   data, R (response), w, n, N, des (design or NULL), variance, link, family
#   U, u_names, u_terms   response model matrix of respondents and its terms
#   C, tot, own, TV   calibration variables of all rows (NA where not observed),
#                  their totals, names of totals of the sample, covariance matrix
#                  of external totals (as in core_totals.R); NULL without `calib`
#   X, y, y_name   outcome model: matrix of all rows, outcome of respondents
#   V              columns of the response model without the outcome, all rows.
#                  With `outcome`, the modelled outcome must be one term of the
#                  response model. It must not occur in others, except in
#                  interactions if it is a factor.
.fit_input <- function(formula, data, calib, outcome, totals, weights, link,
                       family, variance) {
  for (f in list(formula, calib, outcome)) {
    if (is.null(f)) next
    if (!inherits(f, "formula")) {
      stop("`formula`, `calib` and `outcome` must be formulas.", call. = FALSE)
    }
    if ("|" %in% all.names(f)) {
      stop("`|` is not used here: write the response model with the outcome on ",
           "the right-hand side and the calibration variables in `calib`.",
           call. = FALSE)
    }
  }
  svy <- NULL
  if (.is_design(data)) {
    if (!is.null(weights)) stop("The weights come from the design.", call. = FALSE)
    svy <- .read_design(data)
    data <- svy$data
  }
  data <- as.data.frame(data)
  n <- nrow(data)
  w <- if (is.null(svy)) .get_var(weights, data, n, "weights") else svy$w
  has_w <- !is.null(w)
  w <- if (has_w) as.numeric(w) else rep(1, n)
  if (is.null(variance)) variance <- if (has_w) "finite" else "superpopulation"
  variance <- match.arg(variance, c("finite", "superpopulation"))
  if (!is.null(svy)) variance <- "design"

  # ---- response model ----
  tu <- stats::delete.response(stats::terms(formula, data = data))
  if (!attr(tu, "intercept")) {
    stop("The response model must contain an intercept.", call. = FALSE)
  }
  if (length(formula) == 3L) {
    R <- eval(formula[[2L]], data, environment(formula))
    if (length(R) != n || anyNA(R) || !all(R %in% c(0, 1))) {
      stop("The left side of `formula` must be a response indicator (0/1 or ",
           "logical) without NA.", call. = FALSE)
    }
    R <- R == 1
  } else {
    R <- stats::complete.cases(stats::model.frame(tu, data, na.action = stats::na.pass))
  }
  if (!any(R)) stop("No respondents.", call. = FALSE)
  mu <- stats::model.frame(tu, data[R, , drop = FALSE], na.action = stats::na.pass,
                           drop.unused.levels = TRUE)
  one <- vapply(mu, function(v) (is.factor(v) || is.character(v) || is.logical(v)) &&
                  length(unique(v[!is.na(v)])) < 2L, TRUE)
  if (any(one)) {                                # model.matrix(): "contrasts can be applied only to ..."
    stop(paste(names(mu)[one], collapse = ", "), " has one category among respondents, ",
         "so its effect on response cannot be estimated. Merge categories without ",
         "respondents or leave the variable out.", call. = FALSE)
  }
  U <- stats::model.matrix(tu, mu)
  if (ncol(U) < 2L) stop("The response model needs at least one variable.",
                         call. = FALSE)
  if (anyNA(U)) stop("Missing values among respondents in the response model.",
                     call. = FALSE)
  .check_finite(U)
  if (anyNA(w[R]) || any(w <= 0 | is.infinite(w), na.rm = TRUE)) {
    stop("Weights must be positive and finite.", call. = FALSE)
  }
  al <- .aliased(U)
  if (length(al)) {
    stop("Linearly dependent terms in the response model: ",
         paste(al, collapse = ", "), ".", call. = FALSE)
  }
  x <- list(data = data, R = R, w = w, n = n, des = svy$des, variance = variance,
            link = .make_link(link), family = family, U = U, u_names = colnames(U),
            u_terms = tu)
  if (is.null(totals)) totals <- "sample"
  x <- if (is.null(calib)) .input_size(x, totals) else .input_calib(x, calib, totals)
  if (all(R) && "(Intercept)" %in% x$own) {
    stop("There are no nonrespondents in the data.", call. = FALSE)
  }
  if (sum(w[R]) >= x$N) {
    stop("The respondents' weights sum to at least the population size.",
         call. = FALSE)
  }
  if (is.null(outcome)) x else .input_outcome(x, outcome, tu)
}

# Without calibration variables only the size of the population is needed.
.input_size <- function(x, totals) {
  if (identical(unname(totals), "sample")) {
    if (anyNA(x$w)) stop("The population size is needed in `totals`.", call. = FALSE)
    totals <- nmar_totals(c("(Intercept)" = sum(x$w)), from = "sample")
  }
  tt <- .collect_totals(totals, list(~1), NULL, NULL, x$w)
  if (!"(Intercept)" %in% names(tt$tot)) {
    stop("`totals` must contain \"(Intercept)\", the population size.", call. = FALSE)
  }
  x$N <- .check_size(unname(tt$tot["(Intercept)"]))
  x$own <- intersect(tt$own, "(Intercept)")
  x$TV <- tt$V
  x
}

.input_calib <- function(x, calib, totals) {
  R <- x$R
  if (length(calib) == 3L) stop("`calib` must be one-sided.", call. = FALSE)
  tc <- stats::terms(calib, data = x$data)
  if (!attr(tc, "intercept")) {
    stop("`calib` must contain an intercept: its total is the population size.",
         call. = FALSE)
  }
  mc <- stats::model.frame(tc, x$data, na.action = stats::na.pass)
  C <- stats::model.matrix(tc, mc)
  if (anyNA(C[R, ])) stop("Missing calibration variables among respondents.",
                          call. = FALSE)
  .check_finite(C)
  tt <- .collect_totals(totals, list(tc), stats::.getXlevels(tc, mc), C, x$w)
  miss <- setdiff(colnames(C), names(tt$tot))
  if (length(miss)) stop("Missing totals: ", paste(miss, collapse = ", "), ".",
                         call. = FALSE)
  if (all(R) && length(intersect(tt$own, colnames(C)))) {
    stop("There are no nonrespondents in the data: totals of the population are ",
         "needed.", call. = FALSE)
  }
  tot <- tt$tot[colnames(C)]
  .check_size(tot[[1L]])
  dep <- .aliased(C[R, .response_first(C, x$U), drop = FALSE])
  keep <- setdiff(colnames(C), dep)
  .check_dependent(C[R, , drop = FALSE], tot, keep, dep)
  C <- C[, keep, drop = FALSE]
  tot <- tot[keep]
  if (ncol(C) < ncol(x$U)) {
    stop("not identified: ", ncol(x$U), " response parameters, ", ncol(C),
         " calibration variables", if (length(dep))
           " (linearly independent among respondents)", ".", call. = FALSE)
  }
  .check_totals(C[R, , drop = FALSE], tot, tot[[1L]])
  x$C <- C
  x$tot <- tot
  x$N <- tot[[1L]]
  x$own <- intersect(tt$own, keep)
  x$TV <- tt$V
  x
}

.input_outcome <- function(x, outcome, tu) {
  R <- x$R
  if (length(outcome) != 3L) stop("`outcome` must be two-sided.", call. = FALSE)
  to <- stats::terms(outcome, data = x$data)
  # levels that the data do not have would be columns of zeros
  mo <- stats::model.frame(to, x$data, na.action = stats::na.pass,
                           drop.unused.levels = TRUE)
  y <- stats::model.response(mo)[R]
  tx <- stats::delete.response(to)
  X <- stats::model.matrix(tx, mo)
  if (anyNA(X[R, ]) || anyNA(y)) {
    stop("Missing values among respondents in the outcome model.", call. = FALSE)
  }
  .check_finite(X)
  o_contrasts <- attr(X, "contrasts")
  col_term <- stats::setNames(c("1", attr(tx, "term.labels"))[attr(X, "assign") + 1L],
                              colnames(X))
  if (length(al <- .redundant(X, R, x$U))) {
    X <- X[, setdiff(colnames(X), al), drop = FALSE]
  }
  name <- .dp(outcome[[2L]])
  lab <- attr(tu, "term.labels")
  has_y <- vapply(lab, function(l) any(all.vars(str2lang(l)) %in%
                                         all.vars(outcome[[2L]])), TRUE)
  v <- vapply(attr(tu, "variables"), .dp, "")[-1L]
  v <- v[vapply(v, function(l) any(all.vars(str2lang(l)) %in% all.vars(outcome[[2L]])), TRUE)]
  ok <- if (is.numeric(y)) identical(lab[has_y], name) else    # interactions with factors
    name %in% lab && identical(unname(v), name)
  if (!ok) {
    stop("The response model must contain the outcome as modelled, ", name,
         ", in exactly one term.", call. = FALSE)
  }
  tv <- stats::terms(stats::reformulate(c("1", lab[!has_y])), data = x$data)
  environment(tv) <- environment(tu)
  mv <- stats::model.frame(tv, x$data, na.action = stats::na.pass,
                           drop.unused.levels = TRUE)
  x$X <- X
  x$X_term <- col_term[colnames(X)]
  x$y <- y
  x$y_name <- name
  x$outcome <- outcome
  # to build the same matrix from other data
  x$o_frame <- list(terms = stats::terms(mo), xlev = stats::.getXlevels(to, mo),
                    contrasts = o_contrasts)
  x$V <- stats::model.matrix(tv, mv)
  x$v_frame <- list(terms = stats::terms(mv), xlev = stats::.getXlevels(tv, mv))
  .check_finite(x$V)
  x
}

# Names of the columns of M, those of the response model U first.
.response_first <- function(M, U) {
  first <- colnames(M) %in% c("(Intercept)", colnames(U))
  colnames(M)[order(!first)]
}

# Columns of the outcome model X to leave out: a response covariate can be a linear
# combination of the other terms, such as u in y ~ poly(u, 3) + z | u. The response
# covariates stay, because the methods expect them in both models, and the model is the
# same without one of the other columns. It is an error if the other terms depend on each
# other, or if the combination holds among respondents only.
.redundant <- function(X, R, U) {
  al <- .aliased(X[R, , drop = FALSE])
  if (!length(al)) return(al)
  own <- setdiff(colnames(X), setdiff(colnames(U), "(Intercept)"))
  k <- .response_first(X, U)
  dep <- .aliased(X[R, k, drop = FALSE])
  all_rows <- X[stats::complete.cases(X), k, drop = FALSE]
  if (length(.aliased(X[R, own, drop = FALSE])) || !setequal(dep, .aliased(all_rows))) {
    stop("Linearly dependent terms in the outcome model among respondents: ",
         paste(al, collapse = ", "), ".", call. = FALSE)
  }
  dep
}

# Calibration variables that depend on others among respondents are left out if
# their totals agree with this. Otherwise no weights can reproduce the totals,
# for example of a category without respondents.
.check_dependent <- function(C, tot, keep, dep) {
  if (!length(dep)) return(invisible())
  b <- qr.coef(qr(C[, keep, drop = FALSE]), C[, dep, drop = FALSE])
  gap <- abs(drop(tot[keep] %*% b) - tot[dep])
  bad <- dep[gap > 1e-6 * pmax(abs(tot[dep]), tot[[1L]] * 1e-3)]
  if (length(bad)) {
    zero <- colSums(C[, bad, drop = FALSE] != 0) == 0
    stop("No weights can reproduce the totals of ", paste(bad, collapse = ", "),
         if (any(zero)) ": categories without respondents must be merged" else
           ": among respondents they are combinations of other variables", ".",
         call. = FALSE)
  }
}
