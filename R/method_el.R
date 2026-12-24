# Empirical likelihood -----------------------------------------------------
#
# With a_i = w_i / p_i(gamma), gamma minimises the distance P(gamma) between a_i
# and the weights a_i k_i, k_i > 0, that reproduce all totals (core_el.R). The
# final weights are a_i k_i.
#
# Assumptions:
#   - the response model is correct, and p_i > 0 for all units. No outcome model
#     is needed;
#   - calibration variables that are not in the response model do not affect
#     response given the outcome and the variables of the response model, and they
#     predict the outcome given these variables among nonrespondents;
#   - some positive weights of the respondents reproduce all totals. This does not
#     depend on gamma.
#
# With as many totals as parameters k_i = 1, so this is method "calib". The
# likelihood is then the same at every solution and cannot choose between them.
# With more totals this is not the estimator of Qin, Leung and Shao (2002) in
# el_engine(): there the likelihood is that of a random sample from the
# population, here P has the curvature of the variance of the equations when
# only response is random (known totals or, with w = 1, totals of the sample).

.method_el <- function() {
  list(label = "empirical likelihood", needs = "calib", fit = .fit_el,
       mean = .mean_el)
}

.fit_el <- function(x, control) {
  if (ncol(x$C) == ncol(x$U)) {
    out <- .fit_calib(x, control)
    if (out$converged) {
      out$cal_factor <- rep(1, length(out$weights))
      out$el_ratio <- c(statistic = 0, df = 0, p.value = NA)
    }
    return(out)
  }
  o <- .calib_design(x)
  d <- o$d
  d$el <- TRUE
  s <- .solve_el(d, control)
  if (!is.null(s$roots)) colnames(s$roots) <- c(x$u_names, "el_ratio")
  out <- .calib_result(s, d, o$nr, x)
  if (!s$converged) return(out)
  p <- .el_profile(s$xi, d, deriv = FALSE)
  out$cal_factor <- unname(p$k)
  out$weights <- out$weights * p$k
  out$el_ratio <- .el_test(p$value, s$xi, d, x$des)
  out
}

# Local minima of P; the smallest is used. The starts of .solve_starts() can all
# lead to the same one. So the search goes on from there along the profile of P
# over the coefficient of every variable that is not a calibration variable,
# where the other coefficients follow in the direction -H_oo^{-1} H_oj.
.solve_el <- function(d, control) {
  run <- function(g) {                           # svd() may fail for huge a_i
    tryCatch(.gamma_el(g, d, control), error = function(e)
      list(xi = g, conv = FALSE, iter = 0L))
  }
  one <- function(g) {
    e <- run(.gamma_ck(g, d, control)$xi)
    if (e$conv) e else run(g)
  }
  s <- withCallingHandlers(.solve_starts(one, d, control), warning = function(w) {
    if (grepl("see `roots`", conditionMessage(w))) invokeRestart("muffleWarning")
  })
  if (!s$converged) return(s)
  P <- function(g) .el_profile(g, d, deriv = FALSE)$value
  sols <- unname(if (is.null(s$roots)) rbind(s$xi) else s$roots)
  val <- apply(sols, 1L, P)
  if (control$multistart) {
    g <- sols[which.min(val), ]
    U <- cbind(d$V, d$y)
    H <- .el_profile(g, d)$H
    r2 <- colSums(stats::lm.fit(d$Cmat, U)$residuals^2) > 1e-8 * colSums(U^2)
    for (j in which(r2)) for (k in c(-4, -2, 2, 4)) {
      v <- replace(numeric(length(g)), j, 1)
      v[-j] <- -.solve_safe(H[-j, -j, drop = FALSE], H[-j, j])
      e <- run(g + v * k / stats::sd(U[, j]))
      new <- e$conv && all(apply(sols, 1L, function(o)
        max(abs(o - e$xi) / pmax(abs(o), d$typ))) > 1e-5)
      if (new) {
        sols <- rbind(sols, unname(e$xi))
        val <- c(val, P(e$xi))
      }
    }
  }
  s$xi <- sols[which.min(val), ]
  s$roots <- NULL
  if (length(val) > 1L) {
    s$roots <- cbind(sols, 2 * val)[order(val), ]
    warning("The empirical likelihood has ", length(val), " local maxima; see ",
            "`roots`. The highest one is used.", call. = FALSE)
  }
  s
}

# Ratio test of the totals beyond the number of parameters. The statistic is
# chi-squared if the variance implied by P is that of the calibration equations:
# known totals and a finite population, or totals of the sample with w = 1.
# Otherwise the p-value is NA; .calib_test() can be used.
.el_test <- function(P, xi, d, des) {
  df <- ncol(d$Cmat) - length(xi)
  d0 <- d
  d0$el <- FALSE
  ok <- is.null(des) &&
    isTRUE(all.equal(.ck_vmat(xi, d0), .ck_vmat(xi, d), tolerance = 1e-8))
  c(statistic = 2 * P, df = df,
    p.value = if (ok) stats::pchisq(2 * P, df, lower.tail = FALSE) else NA)
}

# Means with the weights a k. To first order, k replaces z by its residual from a
# regression on c, plus the regression on the totals (.row_Y1). The row is that
# of e = z - mean: sum_R a k e = 0, so the estimate that .row_var() subtracts
# when N is not known is zero. .row_Y1() leaves out k there.
.mean_el <- function(fit, Z) {
  if (!isTRUE(fit$d$el)) return(.mean_calib(fit, Z))
  k <- fit$weights
  est <- colSums(k * Z) / sum(k)
  se <- rep(NA_real_, length(est))
  if (!is.null(fit$parts)) for (j in seq_along(est)) {
    d <- fit$d
    e <- Z[, j] - est[j]
    d$g <- function(y) e
    r <- .row_Y1(unname(fit$coefficients), d, fit$nr, fit$parts$a)
    r$est <- 0
    se[j] <- sqrt(max(.row_var(fit$parts, r, d, fit$nr, fit$input$des), 0)) / d$N
  }
  list(est = est, se = se)
}
