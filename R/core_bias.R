# Bias of the estimate under response at random ----------------------------

# Calibration variables and totals for the response-at-random estimator; own:
# totals that come from the sample.
.mar_vars <- function(object, adjust) {
  d <- object$d
  nr <- object$nr
  if (ncol(object$cal$C) < 2L) {                 # no known totals: use the sample
    if (nr$n && !(nr$cov_obs && nr$w_obs)) {
      stop("Without totals of covariates, ps_bias() needs the covariates and ",
           "weights of all nonrespondents.")
    }
    U <- cbind(d$V, if (adjust == "all") d$X)
    U0 <- cbind(nr$V, if (adjust == "all") nr$X)
    k <- !duplicated(colnames(U))
    U <- U[, k, drop = FALSE]
    U0 <- U0[, k, drop = FALSE]
    k <- setdiff(colnames(U), .aliased(U))
    U <- U[, k, drop = FALSE]
    U0 <- U0[, k, drop = FALSE]
    tot <- colSums(U * d$w) + colSums(U0 * nr$w)
    return(list(U = U, U0 = U0, tot = tot, own = rep(TRUE, ncol(U)),
                sample = TRUE))
  }
  C <- object$cal$C
  C0 <- nr$Co
  tot <- object$cal$tot
  if (adjust == "response") {
    miss <- setdiff(colnames(d$V), colnames(C))
    if (length(miss)) stop("adjust = \"response\" needs the totals of ",
                           paste(miss, collapse = ", "), ".")
    j <- match(colnames(d$V), colnames(C))
    C <- C[, j, drop = FALSE]
    C0 <- if (!is.null(C0)) C0[, j, drop = FALSE]
    tot <- tot[j]
  }
  own <- .is_own(d, colnames(C))
  if (any(own) && nr$n && is.null(C0)) {
    stop("With totals of the sample, ps_bias() needs the covariates of all ",
         "sampled units.")
  }
  list(U = C, U0 = C0, tot = tot, own = own, sample = FALSE)
}

#' Bias of an estimate that assumes response at random
#'
#' Compares the estimated mean of the target variable with the estimate that
#' would be obtained if response depended on covariates only, and tests the
#' difference.
#'
#' @details
#' The response-at-random estimate uses weights \eqn{w_i / F(u_i'\hat\alpha)}
#' that reproduce the totals of the covariates \eqn{u}. The other estimate is
#' \code{Y1} of \code{object}. Their difference estimates the bias if the
#' response model of \code{object}, including its exclusion restriction, is
#' correct.
#'
#' Sverchkov (2024) divides the difference by the standard error of the
#' response-at-random estimate and calls this a crude approximation. The ratio,
#' reported as \code{bias_ratio},
#' describes how much the bias matters for the usual confidence interval: a
#' ratio of 0.5 lowers the coverage of a 95\% interval to 92\%, a ratio of 1 to
#' 83\%. It is not a test statistic, because it leaves out the sampling error of the estimated
#' bias, which grows as the excluded covariates weaken. The test reported here
#' uses the standard error of the difference, computed from the joint
#' linearisation of both estimates.
#'
#' If the excluded covariates are weak (first-stage F below 10), the Wald
#' interval of the bias is unreliable; see \code{\link{ps_ar}}.
#'
#' @param object A \code{ps_nmar} fit.
#' @param adjust Covariates of the response-at-random adjustment: \code{"all"}
#'   covariates with known totals, or only those of the \code{"response"}
#'   model. If no covariate totals were supplied (\code{method = "mip"}), the
#'   weighted totals of the sample are used.
#' @param level Confidence level.
#' @return Object of class \code{"ps_bias"}: \code{estimates} (both estimates
#'   and the difference with standard errors), \code{test}, \code{bias_ratio},
#'   \code{relative_bias}, \code{confint}.
#' @references
#' Sverchkov, M. (2024). Testing bias of mean estimates due to not missing at
#' random nonresponse with application to the Consumer Expenditure Survey.
#' \emph{BLS Statistical Survey Paper} ST240120.
#' @noRd
ps_bias <- function(object, adjust = c("all", "response"), level = 0.95) {
  adjust <- match.arg(adjust)
  .need_converged(object)
  d <- object$d
  nr <- object$nr
  xi <- unname(object$xi)
  des <- object$design
  z <- .mar_vars(object, adjust)
  U <- z$U
  w <- d$w
  g <- d$g(d$y)
  lk <- d$link
  fn <- function(al) colSums(U * (w * lk$ip(drop(U %*% al)))) - z$tot
  jac <- function(al) {
    e <- drop(U %*% al)
    -crossprod(U * (w * lk$ip(e) * lk$r1(e)), U)
  }
  st <- numeric(ncol(U))
  one <- which(colSums(U != 1) == 0)[1L]
  if (is.na(one)) stop("The calibration variables need an intercept.")
  st[one] <- lk$linkfun(min(max(sum(w) / d$N, 0.01), 0.99))
  s <- .newton(fn, jac, st, scale = colSums(abs(U) * w) + abs(z$tot))
  if (!s$conv) stop("The response-at-random weights could not be computed: no ",
                    "convergence of the calibration equations.")
  e <- drop(U %*% s$par)
  aM <- w * lk$ip(e)
  om <- aM * lk$r1(e)
  b <- .solve_eq(crossprod(U * om, U), crossprod(U * om, g))
  if (is.null(b)) stop("Singular calibration equations.")
  gr <- g - drop(U %*% b)
  P <- .sand_parts(xi, d, nr, des, object$sampling != "poisson")
  if (is.null(P)) stop("The variance cannot be computed (singular Jacobian).")
  a <- P$a
  y1 <- .row_Y1(xi, d, nr, a, rep(0, nr$n))
  bo <- b * z$own
  ub <- drop(U %*% bo)
  ub0 <- if (any(z$own) && nr$n) drop(z$U0 %*% bo) else rep(0, nr$n)
  mar <- sum(aM * g) / d$N

  # Expected contributions of nonrespondents, needed with mean-score equations:
  # E_0{p(Y) a_M/w (g(Y) - u'b) - [difference only] g(Y)} + u'b.
  G0 <- function(diff) {
    if (d$method != "mip" || !nr$n) return(rep(0, nr$n))
    k <- .kernel(xi, d, nr$X, nr$V)
    u0 <- if (z$sample) z$U0 else object$full$C[nr$rows, colnames(U), drop = FALSE]
    G <- .gmat(d, k$Y)
    ip0 <- lk$ip(drop(u0 %*% s$par))
    v <- lk$p(k$E) * ip0 * (G - drop(u0 %*% b))
    rowSums(k$W0 * (if (diff) v - G else v)) + ub0
  }
  # derivative with respect to the totals behind P$Vt
  nmT <- if (d$method == "mip") character(0) else .cal_names(d)
  bT <- stats::setNames(numeric(length(nmT)), nmT)
  i <- intersect(nmT, colnames(U))
  bT[i] <- drop(b)[match(i, colnames(U))]
  row <- function(diff) {
    one <- as.numeric(diff)
    Dl <- aM * gr - one * y1$Dl
    AR <- aM * gr + w * ub - one * y1$AR
    GR <- (aM * gr) / a + ub - one * y1$GR
    list(AR = AR, ARc = nr$w0 * ub0 - one * y1$ARc, GR = GR, G0 = G0(diff), Dl = Dl,
         D = if (diff) -y1$D else numeric(length(xi)),
         Fu = function(c) sum(a * (GR - c)^2),
         est = mar - one * y1$est,
         dT = bT - (if (diff && !is.null(y1$dT)) y1$dT else 0))
  }
  nr$w0 <- if (nr$n && nr$w_obs) nr$w else rep(0, nr$n)
  se <- vapply(c(FALSE, TRUE), function(f)
    sqrt(max(.row_var(P, row(f), d, nr, des), 0)) / d$N, 0)
  nm <- unname(object$estimates["Y1"])
  df <- .des_df(des)
  D <- mar - nm
  tq <- stats::qt((1 + level) / 2, df)
  est <- rbind("Response at random" = c(mar, se[1L]),
               "Not at random (Y1)" = c(nm, unname(object$se["Y1_sandwich"])),
               "Bias of the first" = c(D, se[2L]))
  colnames(est) <- c("Estimate", "Std. Error")
  fs <- tryCatch(.first_stage(object), error = function(e) NULL)
  out <- list(estimates = est,
              test = c(statistic = D / se[2L], df = df,
                       p.value = 2 * stats::pt(-abs(D / se[2L]), df)),
              bias_ratio = D / se[1L], relative_bias = D / nm,
              confint = c(D - tq * se[2L], D + tq * se[2L]), level = level,
              adjust = colnames(U), first_stage = fs)
  class(out) <- "ps_bias"
  out
}

#' @exportS3Method
#' @noRd
print.ps_bias <- function(x, digits = 4L, ...) {
  cat("Bias of the estimate under response at random\n")
  cat("Covariates adjusted for: ",
      paste(setdiff(x$adjust, "(Intercept)"), collapse = ", "), "\n\n", sep = "")
  print(signif(x$estimates, digits + 1L))
  cat("\n", 100 * x$level, "% interval for the bias: [",
      paste(signif(x$confint, digits), collapse = ", "), "], p = ",
      format.pval(x$test[["p.value"]], 3), "\n", sep = "")
  cat("Relative bias: ", signif(100 * x$relative_bias, 3), "%; bias / standard ",
      "error of the first estimate: ", signif(x$bias_ratio, 3), "\n", sep = "")
  if (isTRUE(x$first_stage$F < 10)) {
    cat("Weak identification of gamma_y (F = ", signif(x$first_stage$F, 3),
        "): the interval is unreliable, see ps_ar().\n", sep = "")
  }
  invisible(x)
}
