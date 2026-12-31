# Bias of the estimate under response at random ----------------------------

# Calibration variables and totals for the response-at-random estimator; own:
# totals that come from the sample.
.mar_vars <- function(object, adjust) {
  d <- object$d
  nr <- object$nr
  if (ncol(object$cal$C) < 2L) {                 # no known totals: use the sample
    if (nr$n && !(nr$cov_obs && nr$w_obs)) {
      stop("Without totals of covariates, nmar_bias() needs the covariates and ",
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
    stop("With totals of the sample, nmar_bias() needs the covariates of all ",
         "sampled units.")
  }
  list(U = C, U0 = C0, tot = tot, own = own, sample = FALSE)
}

#' Bias of an estimate that assumes response at random
#'
#' Compares the mean of \code{\link{nmar}} with the mean that one would get if response
#' depended on covariates only, and tests the difference.
#'
#' @details
#' The estimate under response at random uses weights that reproduce the totals of the
#' covariates, with the same link as the method but without the outcome in the response model.
#' The difference to the mean of \code{nmar()} is its bias if the response model of
#' \code{nmar()}, including the instruments, is correct. The test therefore does not decide
#' between both assumptions: it assumes that the NMAR model is right.
#'
#' The standard error of the difference takes into account that both estimates come from the
#' same sample. In simulations (800 units with 60\% response, 400 samples) it was within 8\% of
#' the standard deviation.
#'
#' \code{bias_ratio} is the difference divided by the standard error of the first estimate. It
#' shows how much the bias matters for the usual confidence interval: a ratio of 0.5 lowers the
#' coverage of a 95\% interval to 92\%, a ratio of 1 to 83\%. Sverchkov (2024) uses this ratio as
#' a crude test. It is not one, because it leaves out the sampling error of the bias, which grows
#' as the instruments weaken.
#'
#' With weak instruments (F below 10, see \code{\link{nmar_diagnostics}}) the interval of the bias
#' is unreliable; see \code{\link{nmar_weak_ci}}.
#'
#' @param object Result of \code{\link{nmar}} with \code{\link{method_calib}},
#'   \code{\link{method_el}}, \code{\link{method_exptilt}} or
#'   \code{\link{method_selection}(estimator = "calibration")}.
#' @param adjust Covariates of the estimate under response at random: \code{"all"}, or only those
#'   of the \code{"response"} model. Totals are those of the method, or of the sample if the
#'   method uses none.
#' @param level Confidence level.
#' @return Object of class \code{"nmar_bias"}: \code{estimates} (both means and the difference with
#'   standard errors), \code{test}, \code{confint} (interval of the bias), \code{bias_ratio},
#'   \code{relative_bias}, \code{adjust} and \code{first_stage}.
#' @references
#' Sverchkov, M. (2024). Testing bias of mean estimates due to not missing at random nonresponse
#' with application to the Consumer Expenditure Survey. BLS Statistical Survey Paper ST240120.
#' @seealso \code{\link{nmar_sensitivity}} for assumptions between both
#' @examples
#' set.seed(1)
#' d <- data.frame(age = runif(1000, 25, 64), size = 1 + rpois(1000, 1.5))
#' d$y <- 7 + 0.03 * d$age - 0.1 * d$size + rnorm(1000, 0, 0.4)
#' d$y[runif(1000) > plogis(6.3 - 0.8 * d$y + 0.1 * d$size)] <- NA
#' nmar_bias(nmar(y ~ age + size | size, d, method = method_calib()))
#' @keywords tool
#' @export
nmar_bias <- function(object, adjust = c("all", "response"), level = 0.95) {
  adjust <- match.arg(adjust)
  object <- .as_ps(object, "nmar_bias()", .tool_engines$response)
  .need_converged(object)
  d <- object$d
  nr <- object$nr
  xi <- unname(object$xi)
  des <- object$design
  z <- .mar_vars(object, adjust)
  U <- z$U
  w <- d$w
  P <- .sand_parts(xi, d, nr, des, object$sampling != "poisson")
  if (is.null(P)) stop("The variance cannot be computed (singular Jacobian).")
  a <- P$a
  y1 <- if (is.null(object$engine)) .row_Y1(xi, d, nr, a, rep(0, nr$n)) else
    .tool_row(object)
  origin <- if (is.null(y1$origin)) 0 else y1$origin
  g <- d$g(d$y) - origin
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
    G <- .gmat(d, k$Y) - origin
    ip0 <- lk$ip(drop(u0 %*% s$par))
    v <- lk$p(k$E) * ip0 * (G - drop(u0 %*% b))
    rowSums(k$W0 * (if (diff) v - G else v)) + ub0
  }
  # derivative with respect to the totals behind P$Vt
  nmT <- if (d$method == "mip") character(0) else .cal_names(d)
  bT <- stats::setNames(numeric(length(nmT)), nmT)
  i <- intersect(nmT, colnames(U))
  bT[i] <- drop(b)[match(i, colnames(U))]
  # Finite population: a unit contributes ET on average over response and GR given its
  # outcome. The sum of 2 GR ET - GR^2 over the population is estimated with weights a.
  row <- function(diff) {
    one <- as.numeric(diff)
    Dl <- aM * gr - one * y1$Dl
    AR <- aM * gr + w * ub - one * y1$AR
    GR <- (aM * gr) / a + ub - one * y1$GR
    ET <- (AR - (1 - w / a) * Dl) / w
    list(AR = AR, ARc = nr$w0 * ub0 - one * y1$ARc, GR = GR, G0 = G0(diff), Dl = Dl,
         D = if (diff) -y1$D else numeric(length(xi)),
         Fu = function(c) sum(a * (2 * (GR - c) * (ET - c) - (GR - c)^2)),
         est = mar - one * y1$est, dN = if (diff && !is.null(y1$dN)) -y1$dN,
         dT = bT - (if (diff && !is.null(y1$dT)) y1$dT else 0))
  }
  nr$w0 <- if (nr$n && nr$w_obs) nr$w else rep(0, nr$n)
  se <- vapply(c(FALSE, TRUE), function(f)
    sqrt(max(.row_var(P, row(f), d, nr, des), 0)) / d$N, 0)
  mar <- mar + origin
  nm <- object$estimates[[1L]]
  df <- .des_df(des)
  D <- mar - nm
  tq <- stats::qt((1 + level) / 2, df)
  est <- rbind("Response at random" = c(mar, se[1L]),
               "Not at random (Y1)" = c(nm, object$se[[1L]]),
               "Bias of the first" = c(D, se[2L]))
  if (!is.null(object$engine)) rownames(est)[2L] <- "Not at random"
  colnames(est) <- c("Estimate", "Std. Error")
  fs <- tryCatch(.first_stage(object), error = function(e) NULL)
  out <- list(estimates = est,
              test = c(statistic = D / se[2L], df = df,
                       p.value = 2 * stats::pt(-abs(D / se[2L]), df)),
              bias_ratio = D / se[1L], relative_bias = D / nm,
              confint = c(D - tq * se[2L], D + tq * se[2L]), level = level,
              adjust = colnames(U), first_stage = fs)
  class(out) <- "nmar_bias"
  out
}

#' @exportS3Method
#' @noRd
print.nmar_bias <- function(x, digits = 4L, ...) {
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
        "): the interval is unreliable, see nmar_weak_ci().\n", sep = "")
  }
  invisible(x)
}
