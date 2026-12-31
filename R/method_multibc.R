# Multiple bias calibration (Cho, Kim and Qiu, 2025) ------------------------
#
# Empirical likelihood with several response models pi_1, ..., pi_m. Weights p_i of
# the n1 respondents maximise  sum log p_i + n0 log(1 - W)  subject to
#   sum p_i = 1,  sum p_i pi_ki = W for every k,  sum p_i a_i = mean of a,
# a_i the calibration variables (their eq. 13).
#
# Assumptions: units are independent and identically distributed (no survey
# weights); one of the response models is correct; all of them have the correct
# mean response rate. A wrong model does not have it by itself. It is imposed by a
# shift of the intercept that uses the outcome model for the full population
# (eq. 16), so the estimator is protected against wrong response models only as far
# as the outcome model is correct. The outcome model is estimated from a validation
# sample without missing values. The EL-M algorithm for data without one (eq. 17-18)
# is left out: the right-hand side of eq. 17 is the mean of pi_k only for the correct
# model. In the authors' own results the bias of the mean (-0.011 to 0.010) is the
# same for n = 1000 and 4000. With n = 500 000 the outcome model stays wrong and one
# respondent has 6% of the total weight.
# The response models are estimated by calibration weighting; models without the
# outcome by maximum likelihood. Standard errors: bootstrap of all steps.

.method_multibc <- function() {
  list(label = "multiple bias calibration", needs = c("calib", "outcome"),
       fit = .fit_mbc, mean = .mean_mbc)
}

# response: list of one-sided formulas, the response models; names are used in results
# links: one link, or one for each of them; NULL for that of nmar_fit()
# validation: data frame of independent units from the same population, with the
#             outcome and the covariates of `outcome` observed for all
.fit_mbc <- function(x, control, response, links = NULL, validation = NULL, B = 200L) {
  if (x$variance != "superpopulation" || any(x$w != 1)) {
    stop("method = \"multibc\" is for independent and identically distributed units: ",
         "survey weights and designs are not supported.", call. = FALSE)
  }
  if (!identical(x$family$family, "gaussian") || x$family$link != "identity") {
    stop("method = \"multibc\" needs a normal outcome model.", call. = FALSE)
  }
  if (length(setdiff(colnames(x$C), x$own))) {
    stop("method = \"multibc\" uses the totals of the sample.", call. = FALSE)
  }
  if (anyNA(x$C) || anyNA(x$X)) {
    stop("The covariates of all sampled units are needed.", call. = FALSE)
  }
  if (!is.data.frame(validation)) {
    stop("method = \"multibc\" needs `validation`, a data frame from the same population ",
         "in which the outcome is observed for all units.", call. = FALSE)
  }
  if (inherits(response, "formula")) response <- list(response)
  K <- length(response)
  if (!K) stop("At least one response model is needed.", call. = FALSE)
  links <- if (is.null(links)) list(x$link) else lapply(links, .make_link)
  if (!length(links) %in% c(1L, K)) {
    stop("`link` must have one element, or one for each of the ", K, " response models.",
         call. = FALSE)
  }
  models <- lapply(seq_len(K), function(k) {
    m <- .response_model(response[[k]], x)
    m$link <- links[[min(k, length(links))]]
    m
  })
  names(models) <- .model_names(response)
  lab <- function(k) .model_label(names(models), k)
  key <- vapply(models, function(m) paste(c(m$link$name, m$y, sort(colnames(m$V))),
                                          collapse = "\r"), "")
  for (k in seq_len(K)) {
    if (!models[[k]]$y && ncol(models[[k]]$V) < 2L) {
      stop("Response model ", lab(k), " has no covariates: response completely at ",
           "random cannot be one of the models.", call. = FALSE)
    }
    if (k > match(key[k], key)) {
      stop("Response models ", lab(match(key[k], key)), " and ", lab(k),
           " are the same.", call. = FALSE)
    }
  }
  val <- .mbc_validation(x, validation)
  s <- list(models = models, C = x$C, X = x$X, R = x$R, val = val,
            y = replace(rep(NA_real_, x$n), x$R, x$y), gh = .gh_normal(control$n_gh))
  f <- .mbc_solve(s, control)
  g <- lapply(models, function(m) {
    nm <- c(colnames(m$V), if (m$y) x$y_name)
    stats::setNames(rep(NA_real_, length(nm)), nm)
  })
  if (!is.null(f)) for (k in seq_len(K)) g[[k]][] <- f$gamma[[k]][seq_along(g[[k]])]
  out <- list(coefficients = .model_coef(g, x$y_name), converged = !is.null(f), s = s,
              B = B, response = data.frame(
                response = vapply(models, .model_rhs, "", y_name = x$y_name),
                link = vapply(models, function(m) m$link$name, ""),
                row.names = names(models)))
  if (!is.null(f)) {
    out$weights <- f$p * x$n
    out$models <- g
    out$shift <- f$shift
    out$outcome <- f$nu
    out$rate <- f$W
  }
  out
}

# Outcome and model matrix of the validation sample, with the levels, contrasts and
# transformations (scale(), poly(), ...) of the data: the coefficients estimated here
# are applied to the columns of x$X.
.mbc_validation <- function(x, validation) {
  o <- x$o_frame
  # otherwise model.frame() would look for them in the workspace
  miss <- setdiff(intersect(all.vars(o$terms), names(x$data)), names(validation))
  if (length(miss)) {
    stop("`validation` does not have the variables ", paste(miss, collapse = ", "), ".",
         call. = FALSE)
  }
  mf <- tryCatch(stats::model.frame(o$terms, validation, na.action = stats::na.pass,
                                    xlev = o$xlev),
                 error = function(e) stop("`validation`: ", conditionMessage(e),
                                          call. = FALSE))
  na <- vapply(mf, anyNA, TRUE)
  if (any(na)) {
    stop("`validation` has missing values in ", paste(names(mf)[na], collapse = ", "),
         ".", call. = FALSE)
  }
  y <- stats::model.response(mf)
  if (!is.numeric(y) && !is.logical(y)) {
    stop("The outcome in `validation` must be numeric.", call. = FALSE)
  }
  X <- stats::model.matrix(o$terms, mf, contrasts.arg = o$contrasts)
  .check_finite(cbind(X, matrix(as.numeric(y), dimnames = list(NULL, x$y_name))),
                " `validation`")
  if (!identical(colnames(X), colnames(x$X))) {
    stop("`validation` gives other columns of the outcome model than the data.",
         call. = FALSE)
  }
  if (nrow(X) <= ncol(X)) stop("`validation` is too small.", call. = FALSE)
  if (length(al <- .aliased(X))) {
    stop("The outcome model cannot be estimated from `validation`; linearly dependent ",
         "there: ", paste(al, collapse = ", "), ".", call. = FALSE)
  }
  list(X = X, y = as.numeric(y))
}

# ---- Lists of models, also for method "multirobust" ----

# Response model from a one-sided formula: V, the covariates of all units, and y, is the
# outcome in it?
.response_model <- function(f, x) {
  if (!inherits(f, "formula") || length(f) != 2L) {
    stop("A response model must be a one-sided formula, for example ~ ", x$y_name,
         " + x.", call. = FALSE)
  }
  tt <- stats::terms(f, data = x$data)
  if (!attr(tt, "intercept")) {
    stop("A response model must have an intercept.", call. = FALSE)
  }
  lab <- attr(tt, "term.labels")
  y <- lab == x$y_name
  yv <- all.vars(x$outcome[[2L]])
  if (any(vapply(lab[!y], function(l) any(all.vars(str2lang(l)) %in% yv), TRUE))) {
    stop("The outcome must be a term of the response model as in the main formula: ",
         x$y_name, ".", call. = FALSE)
  }
  tv <- stats::terms(stats::reformulate(c("1", lab[!y])))
  environment(tv) <- environment(f)
  V <- stats::model.matrix(tv, stats::model.frame(tv, x$data, na.action = stats::na.pass,
                                                  drop.unused.levels = TRUE))
  if (anyNA(V)) stop("The covariates of the response models must be observed for all ",
                     "units.", call. = FALSE)
  .check_finite(V)
  list(V = V, y = any(y))
}

# Names of a list of models: their numbers where there are none.
.model_names <- function(l) {
  nm <- names(l) %||% character(length(l))
  i <- is.na(nm) | !nzchar(nm)
  nm[i] <- seq_along(l)[i]
  if (anyDuplicated(nm)) stop("The names of the models must differ.", call. = FALSE)
  nm
}

# Number of model k, or its name in quotation marks, for messages.
.model_label <- function(nm, k) {
  if (is.null(nm) || nm[k] == k) as.character(k) else dQuote(nm[k], FALSE)
}

.model_rhs <- function(m, y_name = NULL) {
  v <- setdiff(c(if (isTRUE(m$y)) y_name, colnames(m$V)), "(Intercept)")
  if (length(v)) paste(v, collapse = " + ") else "1"
}

# Coefficients of all response models in one vector, each as intercept, outcome,
# covariates. With several models their names stand in front.
.model_coef <- function(l, y_name) {
  l <- lapply(l, function(b) b[order(match(names(b), c("(Intercept)", y_name), 3L))])
  if (length(l) > 1L) for (k in seq_along(l)) if (length(l[[k]])) {
    names(l[[k]]) <- paste0(names(l)[k], ": ", names(l[[k]]))
  }
  b <- unlist(unname(l))
  if (is.null(b)) numeric(0) else b
}

# All steps for one sample; NULL if one of them has no solution.
.mbc_solve <- function(s, control) {
  R <- s$R
  n <- length(R)
  n1 <- sum(R)
  y <- s$y[R]
  C <- s$C[R, , drop = FALSE]
  tot <- colSums(s$C)
  gam <- lapply(s$models, function(m) {
    V <- m$V
    L <- m$link
    if (!m$y) {
      f <- suppressWarnings(stats::glm.fit(V, as.numeric(R),
                                           family = stats::binomial(L$name)))
      return(if (f$converged) c(unname(f$coefficients), 0))
    }
    .mbc_calib(V[R, , drop = FALSE], y, C, tot, n, L, control)
  })
  if (any(vapply(gam, is.null, TRUE))) return(NULL)
  eta0 <- lapply(seq_along(gam), function(k)
    drop(s$models[[k]]$V %*% gam[[k]][-length(gam[[k]])]))
  gy <- vapply(gam, function(g) g[length(g)], 0)
  at <- function(k, y, i) eta0[[k]][i] + gy[k] * y
  # ---- outcome model ----
  P <- ncol(s$X)
  f <- stats::lm.fit(s$val$X, s$val$y)
  if (f$rank < P) return(NULL)
  nu <- c(f$coefficients, sigma = sqrt(mean(f$residuals^2)))
  Y <- drop(s$X %*% nu[seq_len(P)]) + outer(rep(nu[[P + 1L]], n), s$gh$z)
  # ---- shift of the intercepts: mean response rate n1 / n ----
  shift <- vapply(seq_along(gam), function(k) {
    L <- s$models[[k]]$link
    e <- at(k, Y, seq_len(n))
    f <- function(a) sum(drop(L$p(e + a) %*% s$gh$w)) - n1
    a <- 0
    for (it in 1:20) {                                    # Newton
      p <- L$p(e + a)
      st <- (n1 - sum(drop(p %*% s$gh$w))) / sum(drop((p * L$r1(e + a)) %*% s$gh$w))
      if (!is.finite(st) || abs(a <- a + st) > 20) break
      if (abs(st) < 1e-11) return(a)
    }
    tryCatch(stats::uniroot(f, c(-20, 20), tol = 1e-11)$root,
             error = function(e) NA_real_)
  }, 0)
  if (anyNA(shift)) return(NULL)
  pr <- vapply(seq_along(gam), function(k)
    s$models[[k]]$link$p(at(k, y, R) + shift[k]), y)
  a <- C[, -1L, drop = FALSE]
  a <- t((t(a) - tot[-1L] / n) / apply(a, 2L, stats::sd))
  f <- .mbc_final(pr, a, n - n1)
  if (is.null(f)) return(NULL)
  list(p = f$p, W = f$W, gamma = gam, shift = shift, nu = nu)
}

# Calibration weighting with weights 1. The regression version of method "calib".
.mbc_calib <- function(V, y, C, tot, n, L, control) {
  U <- cbind(V, y)
  if (ncol(C) < ncol(U)) stop("not identified: a response model has more ",
                              "parameters than calibration variables.", call. = FALSE)
  M <- if (ncol(C) == ncol(U)) diag(ncol(U)) else t(qr.coef(qr(C), U))
  CM <- C %*% t(M)
  h <- function(g) drop(crossprod(CM, L$ip(drop(U %*% g)))) - drop(M %*% tot)
  J <- function(g) {
    e <- drop(U %*% g)
    -crossprod(CM * (L$ip(e) * L$r1(e)), U)
  }
  sc <- colSums(abs(CM)) + abs(drop(M %*% tot)) + 1e-300
  g0 <- c(L$linkfun(nrow(U) / n), numeric(ncol(U) - 1L))
  for (k in c(0, -.5, .5, -1, 1)) {
    g <- g0
    g[length(g)] <- k / stats::sd(y)
    g[1L] <- g[1L] - g[length(g)] * mean(y)
    r <- .newton(h, J, g, scale = sc, tol = control$tol, maxit = control$maxit)
    if (r$conv) return(unname(r$par))
  }
  NULL
}

# max sum log p_i subject to sum p_i = 1, sum p_i G_i = 0; NULL without a solution. Then
# lambda diverges and the weights vanish.
.mbc_el <- function(G, lambda = NULL) {
  n <- nrow(G)
  # a constant covariate in a bootstrap sample, or two equal response models
  if (!all(is.finite(G)) || any(colSums(abs(G)) == 0)) return(NULL)
  f <- .el_inner(rep(1, n), G, numeric(ncol(G)), lambda, n0 = 0)
  if (!f$conv || abs(sum(f$k) / n - 1) > 1e-6) return(NULL)
  list(lambda = f$lambda, p = f$k / n)
}

# Weights of eq. (13). The problem is concave in (p, W), so the solution is unique.
# With the multipliers l(W) of the inner problem, W solves
#   n1 * sum_k l_k(W) = n0 / (1 - W),
# and the difference of both sides decreases in W. A feasible W to start from comes
# from the constraints without W; if these have no solution, neither has (13).
.mbc_final <- function(pr, a, n0) {
  m <- ncol(pr)
  n1 <- nrow(pr)
  e0 <- .mbc_el(cbind(pr[, -1L, drop = FALSE] - pr[, 1L], a))
  if (is.null(e0)) return(NULL)
  lam <- numeric(m + ncol(a))
  dif <- function(W) {
    e <- .mbc_el(cbind(pr - W, a), lam)
    if (is.null(e)) return(NA_real_)
    lam <<- e$lambda
    n1 * sum(e$lambda[seq_len(m)]) - n0 / (1 - W)
  }
  W <- sum(e0$p * pr[, 1L])
  d <- dif(W)
  if (is.na(d)) return(NULL)
  dir <- sign(d)
  end <- if (dir > 0) min(apply(pr, 2L, max)) else max(apply(pr, 2L, min))
  step <- (end - W) / 20
  other <- NA_real_
  for (it in seq_len(200L)) {                             # bracket the root
    if (d == 0) break
    v <- dif(W + step)
    if (is.na(v)) {
      step <- step / 2                                    # not feasible: go back
    } else if (sign(v) != dir) {
      other <- W + step
      break
    } else {
      W <- W + step
      step <- min(abs(step) * 2, abs(end - W) / 2) * dir
    }
  }
  if (d != 0) {
    if (is.na(other)) return(NULL)
    W <- tryCatch(stats::uniroot(dif, sort(c(W, other)), tol = 1e-12)$root,
                  error = function(e) NA_real_)
    if (is.na(W)) return(NULL)
  }
  e <- .mbc_el(cbind(pr - W, a), lam)
  if (is.null(e)) NULL else list(p = e$p, W = W, lambda = e$lambda)
}

# Weighted means; standard errors from a bootstrap of all steps. Samples without
# a solution are left out and counted.
.mean_mbc <- function(fit, Z) {
  s <- fit$s
  n <- length(s$R)
  est <- colSums(fit$weights * Z) / n
  if (fit$B < 2L) return(list(est = est, se = rep(NA_real_, length(est))))
  Zf <- matrix(NA_real_, n, ncol(Z))
  Zf[s$R, ] <- Z
  b <- lapply(seq_len(fit$B), function(j) {
    i <- sample.int(n, replace = TRUE)
    b <- s
    b$R <- s$R[i]
    b$y <- s$y[i]
    b$X <- s$X[i, , drop = FALSE]
    b$C <- s$C[i, , drop = FALSE]
    b$models <- lapply(s$models, function(m) {
      m$V <- m$V[i, , drop = FALSE]
      m
    })
    k <- sample.int(length(s$val$y), replace = TRUE)
    b$val <- list(X = s$val$X[k, , drop = FALSE], y = s$val$y[k])
    f <- .mbc_solve(b, fit$control)
    if (!is.null(f)) colSums(f$p * Zf[i, , drop = FALSE][b$R, , drop = FALSE])
  })
  b <- do.call(rbind, b)
  bad <- fit$B - NROW(b)
  if (bad > 0) warning(bad, " of ", fit$B, " bootstrap samples had no solution.",
                       call. = FALSE)
  list(est = est, se = if (NROW(b) > 1L) apply(b, 2L, stats::sd) else
    rep(NA_real_, length(est)))
}
