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
# With more totals `likelihood` matters. "sample", the default, is the likelihood
# of the units as a random sample from the population. With w = 1 and known
# population means it is that of Qin, Leung and Shao (2002). "response" has the
# curvature of the variance of the equations when only response is random, as in
# ps_nmar(). For an iid sample with known population means "sample" is slightly more
# precise, otherwise both are practically equal in simulations. el_engine() uses
# "sample".
#
# Standard errors are first-order: with many extra totals and few respondents they
# are too small (8 extra totals, n = 300: by up to 17%).

.method_el <- function() {
  list(label = "empirical likelihood", needs = "calib", fit = .fit_el,
       mean = .mean_el)
}

.fit_el <- function(x, control, root = c("start", "best"),
                    likelihood = c("sample", "response")) {
  root <- match.arg(root)
  likelihood <- match.arg(likelihood)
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
  if (likelihood == "sample") {                  # units in N, by the respondents' weights
    nr <- length(d$y)
    d$el_n0 <- max(d$N * nr / sum(d$w) - nr, 0)
  }
  s <- .solve_el(d, control, root)
  if (!is.null(s$roots)) {
    colnames(s$roots) <- c(x$u_names, "el_ratio", "max_share")
  }
  out <- .calib_result(s, d, o$nr, x, list(root = root, likelihood = likelihood))
  if (!s$converged) return(out)
  p <- .el_profile(s$xi, d, deriv = FALSE)
  out$cal_factor <- unname(p$k)
  out$weights <- out$weights * p$k
  out$el_ratio <- .el_test(p$value, s$xi, d, x$des)
  out
}

# Local minima of P. The starts of .solve_starts() can all lead to the same one.
# So the search goes on from there along the profile of P over the coefficient of
# every variable that is not a calibration variable, where the other coefficients
# follow in the direction -H_oo^{-1} H_oj.
# root = "start" uses the solution found from response at random, "best" the
# smallest P. P can be small because the variance is large: with a skewed outcome a
# strong effect of y can put a large part of the weight on a few units. `roots`
# has the ratio statistic 2P and the largest share of a unit in the weights.
.solve_el <- function(d, control, root) {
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
  info <- function(g) {
    p <- .el_profile(g, d, deriv = FALSE)
    w <- .a_obs(g, d) * p$k
    c(2 * p$value, max(w) / sum(w))
  }
  sols <- unname(if (is.null(s$roots)) rbind(s$xi) else s$roots)
  val <- t(apply(sols, 1L, info))
  if (control$multistart) {
    g <- sols[which.min(val[, 1L]), ]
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
        val <- rbind(val, info(e$xi))
      }
    }
  }
  use <- if (root == "best") which.min(val[, 1L]) else 1L
  s$xi <- sols[use, ]
  s$roots <- NULL
  if (nrow(sols) > 1L) {
    s$roots <- cbind(sols, val)[union(use, order(val[, 1L])), ]
    warning("The empirical likelihood has ", nrow(sols), " local maxima; see ",
            "`roots`. The ", if (root == "best") "highest one" else
              "one found from response at random", " is used.", call. = FALSE)
  }
  s
}

# Ratio test of the totals beyond the number of parameters. The statistic is
# chi-squared if the variance implied by P is that of the calibration equations:
# for likelihood "sample" known totals (N may be the sample size) of an iid sample,
# for "response" known totals and a finite population, or totals of the sample with
# w = 1. Otherwise the p-value is NA; .calib_test() can be used.
.el_test <- function(P, xi, d, des) {
  df <- ncol(d$Cmat) - length(xi)
  ok <- is.null(des)
  if (is.null(d$el_n0)) {
    d0 <- d
    d0$el <- FALSE
    ok <- ok && isTRUE(all.equal(.ck_vmat(xi, d0), .ck_vmat(xi, d), tolerance = 1e-8))
  } else {
    ok <- ok && all(d$w == 1) && is.null(d$TV) && .u(d) == 0 &&
      !length(setdiff(d$own, "(Intercept)"))
  }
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
