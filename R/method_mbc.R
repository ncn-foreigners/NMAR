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

.method_mbc <- function() {
  list(label = "multiple bias calibration", needs = c("calib", "outcome"),
       fit = .fit_mbc, mean = .mean_mbc)
}

# also: list of one-sided formulas, the other response models
# validation: data frame of independent units from the same population, with the
#             outcome and the covariates of `outcome` observed for all
.fit_mbc <- function(x, control, also = NULL, validation = NULL, B = 200L) {
  if (x$variance != "superpopulation" || any(x$w != 1)) {
    stop("method = \"mbc\" is for independent and identically distributed units: ",
         "survey weights and designs are not supported.", call. = FALSE)
  }
  if (!identical(x$family$family, "gaussian") || x$family$link != "identity") {
    stop("method = \"mbc\" needs a normal outcome model.", call. = FALSE)
  }
  if (length(setdiff(colnames(x$C), x$own))) {
    stop("method = \"mbc\" uses the totals of the sample.", call. = FALSE)
  }
  if (anyNA(x$C) || anyNA(x$X)) {
    stop("The covariates of all sampled units are needed.", call. = FALSE)
  }
  if (!is.data.frame(validation)) {
    stop("method = \"mbc\" needs `validation`, a data frame from the same population ",
         "in which the outcome is observed for all units.", call. = FALSE)
  }
  if (inherits(also, "formula")) also <- list(also)
  models <- c(list(list(U = x$U, V = x$V, y = TRUE)),
              lapply(also, .mbc_model, x = x))
  mf <- stats::model.frame(x$outcome, validation, na.action = stats::na.fail)
  val <- list(X = stats::model.matrix(x$outcome, mf), y = stats::model.response(mf))
  if (nrow(val$X) <= ncol(val$X)) stop("`validation` is too small.", call. = FALSE)
  s <- list(models = models, C = x$C, X = x$X, R = x$R, link = x$link, val = val,
            y = replace(rep(NA_real_, x$n), x$R, x$y), gh = .gh_normal(control$n_gh))
  f <- .mbc_solve(s, control)
  out <- list(coefficients = stats::setNames(if (is.null(f)) rep(NA_real_, ncol(x$U)) else
                f$gamma[[1L]], x$u_names), converged = !is.null(f), s = s, B = B,
              also = also)
  if (!is.null(f)) {
    out$weights <- f$p * x$n
    out$models <- f$gamma
    out$shift <- f$shift
    out$outcome <- f$nu
    out$rate <- f$W
  }
  out
}

.mbc_model <- function(f, x, arg = "also") {
  tt <- stats::terms(f, data = x$data)
  if (length(f) != 2L || !attr(tt, "intercept")) {
    stop("`", arg, "` must contain one-sided formulas with an intercept.",
         call. = FALSE)
  }
  lab <- attr(tt, "term.labels")
  y <- lab == x$y_name
  tv <- stats::terms(stats::reformulate(c("1", lab[!y])))
  environment(tv) <- environment(f)
  V <- stats::model.matrix(tv, stats::model.frame(tv, x$data, na.action = stats::na.pass))
  if (anyNA(V)) stop("The outcome must enter the models in `", arg, "` as in the ",
                     "outcome model, and covariates must be observed.", call. = FALSE)
  list(U = NULL, V = V, y = any(y))
}

# All steps for one sample; NULL if one of them has no solution.
.mbc_solve <- function(s, control) {
  R <- s$R
  n <- length(R)
  n1 <- sum(R)
  y <- s$y[R]
  L <- s$link
  C <- s$C[R, , drop = FALSE]
  tot <- colSums(s$C)
  gam <- lapply(s$models, function(m) {
    V <- m$V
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
  pr <- vapply(seq_along(gam), function(k) L$p(at(k, y, R) + shift[k]), y)
  a <- C[, -1L, drop = FALSE]
  a <- t((t(a) - tot[-1L] / n) / apply(a, 2L, stats::sd))
  f <- .mbc_final(pr, a, n - n1)
  if (is.null(f)) return(NULL)
  list(p = f$p, W = f$W, gamma = gam, shift = shift, nu = nu)
}

# Calibration weighting with weights 1. The regression version of method "calib".
.mbc_calib <- function(V, y, C, tot, n, L, control) {
  U <- cbind(V, y)
  if (ncol(C) < ncol(U)) stop("not identified: a model in `also` has more ",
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

# max sum log p_i subject to sum p_i = 1, sum p_i G_i = 0 (Newton on the dual).
.mbc_el <- function(G, lambda = numeric(ncol(G))) {
  n <- nrow(G)
  f <- function(l) {
    z <- 1 + drop(G %*% l)
    if (any(z <= 1 / n)) Inf else -sum(log(z))
  }
  v <- f(lambda)
  if (!is.finite(v)) v <- f(lambda <- numeric(ncol(G)))
  for (it in 1:100) {
    z <- 1 + drop(G %*% lambda)
    g <- colSums(G / z)
    if (max(abs(g)) < 1e-9 * n * max(abs(G))) {
      # without a solution lambda diverges, g tends to 0 and the weights vanish
      if (abs(sum(1 / z) / n - 1) > 1e-6) return(NULL)
      return(list(lambda = lambda, p = 1 / (n * z), value = v))
    }
    st <- .solve_eq(crossprod(G / z), g)
    if (is.null(st)) return(NULL)
    st <- drop(st)
    k <- 1
    while (!((vn <- f(lambda + k * st)) <= v - 1e-4 * k * sum(st * g) + 1e-12 * abs(v))) {
      k <- k / 2
      if (k < 1e-10) return(NULL)
    }
    lambda <- lambda + k * st
    v <- vn
  }
  NULL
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
