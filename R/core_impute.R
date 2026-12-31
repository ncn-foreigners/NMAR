# Imputation and estimation of population means (Section 4) ----------------

# Draws from f_R (which = "R") or f_0 (which = "Rc") for rows of X, V.
# Sample route: rejection from f_S with acceptance probability p or 1 - p;
# units with very low acceptance rates use the inverse cdf on a fine grid.
.rdraw <- function(xi, d, X, V, which = c("R", "Rc"), max_rounds = 200L) {
  which <- match.arg(which)
  s <- .split(xi, d)
  lin <- drop(X %*% s$beta)
  vg <- .vg(s, d, X, V)
  n <- length(lin)
  if (d$model == "respondents") {
    mu <- d$fam$linkinv(lin)
    return(if (which == "R") d$fam$draw_R(mu, s$disp) else
      d$fam$draw_0(mu, s$disp, vg, s$gy, d$link))
  }
  acc <- if (which == "R") d$link$p else d$link$q
  if (!is.null(d$fam) && n) {                    # sample route, other families
    mu <- d$fam$linkinv(lin)
    return(.draw_tilt(d$fam, mu, s$disp, function(Y, i) log(acc(vg[i] + s$gy * Y))))
  }
  out <- numeric(n)
  todo <- seq_len(n)
  for (k in seq_len(max_rounds)) {
    if (!length(todo)) break
    yy <- stats::rnorm(length(todo), lin[todo], s$sigma)
    ok <- stats::runif(length(todo)) < acc(vg[todo] + s$gy * yy)
    out[todo[ok]] <- yy[ok]
    todo <- todo[!ok]
  }
  if (length(todo)) {
    zz <- seq(-10, 10, length.out = 4001L)
    for (i in todo) {
      yy <- lin[i] + s$sigma * zz
      cdf <- cumsum(stats::dnorm(zz) * acc(vg[i] + s$gy * yy))
      j <- sum(cdf < stats::runif(1L) * cdf[length(cdf)]) + 1L
      out[i] <- yy[min(j, length(yy))]
    }
  }
  out
}

# g applied to a matrix of nodes.
.gmat <- function(d, Y) {
  G <- d$g(as.vector(Y))
  dim(G) <- dim(Y)
  G
}

# Mean m0 and variance v0 of g(Y) under f_0 (eq. 21, 24).
.mom_Rc <- function(xi, d, X, V, k = .kernel(xi, d, X, V)) {
  G <- .gmat(d, k$Y)
  m0 <- rowSums(k$W0 * G)
  list(m0 = m0, v0 = rowSums(k$W0 * (G - m0)^2), k = k, G = G)
}

# Estimated distribution of Z among nonrespondents over the respondents'
# covariate values (eq. 26), with odds o_j = {1 - pi(z_j)} / pi(z_j). With
# unequal sampling weights the donor probabilities are prop. to w_j o_j, which
# estimates the population distribution; with equal weights this is eq. (26).
.p_z0 <- function(xi, d, k = .kernel(xi, d)) {
  l <- k$lodds + log(d$w)
  p <- exp(l - max(l))
  p / sum(p)
}

# Weight of the nonrespondents: the sum of their weights or, if these or the rows
# themselves are missing, N minus the sum of the respondents' weights.
.w_miss <- function(d, nr) if (nr$w_obs) sum(nr$w) else d$N - sum(d$w)

# Sum of the weights. Y(2) and Y(3) are divided by it, not by a known N, so that
# they move with the outcome (Hajek). Both are equal if N comes from the sample.
.N_hat <- function(d, nr) sum(d$w) + .w_miss(d, nr)

# Y(1), Y(2), Y(3), the respondents' mean, and the unit-level quantities used
# for variance estimation.
.estimators <- function(xi, d, nr, imputation = "draw", M = 5L) {
  gy <- d$g(d$y)
  a <- .a_obs(xi, d) * .el_k(xi, d)
  est <- c(Y1 = sum(a * gy) / d$N, Y2 = NA_real_, Y3 = NA_real_,
           naive = sum(d$w * gy) / sum(d$w))
  tr <- sum(d$w * gy)
  W0 <- .w_miss(d, nr)
  Nh <- .N_hat(d, nr)
  if (nr$cov_obs && nr$w_obs) {
    gi <- if (imputation == "mean") .mom_Rc(xi, d, nr$X, nr$V)$m0 else
      rowMeans(matrix(vapply(seq_len(M), function(m)
        d$g(.rdraw(xi, d, nr$X, nr$V, "Rc")), numeric(nr$n)), nr$n))
    est["Y2"] <- (tr + sum(nr$w * gi)) / Nh
  }
  k <- .kernel(xi, d)
  pz <- .p_z0(xi, d, k)
  if (anyNA(pz)) return(est)
  if (imputation == "mean" || nr$n == 0L) {
    est["Y3"] <- (tr + W0 * sum(pz * .mom_Rc(xi, d, k = k)$m0)) / Nh
  } else {
    don <- sample.int(length(pz), nr$n * M, replace = TRUE, prob = pz)
    yy <- .rdraw(xi, d, d$X[don, , drop = FALSE], d$V[don, , drop = FALSE], "Rc")
    w0 <- if (nr$w_obs) nr$w else W0 / nr$n
    est["Y3"] <- (tr + sum(w0 * rowMeans(matrix(d$g(yy), nr$n, M)))) / Nh
  }
  est
}

.need_converged <- function(object) {
  if (!isTRUE(object$converged)) {
    stop("The model did not converge; no results can be derived from it.",
         call. = FALSE)
  }
}

#' Impute outcomes and covariates of nonrespondents
#'
#' Draws values of the outcome for nonrespondents from their estimated distribution given the
#' covariates. If nothing is known about nonrespondents, their covariates are imputed too.
#'
#' @details
#' The distribution follows from the outcome model and the response model: that of respondents,
#' tilted by the odds of nonresponse. It differs from the distribution of respondents with the same
#' covariates, so the usual imputation methods, which assume response at random, are not a
#' substitute.
#'
#' \strong{Nonrespondents without covariates} (Pfeffermann and Sikov, 2011, Section 4). Fit
#' \code{\link{method_selection}} with \code{totals} of the population and use
#' \code{covariates = "impute"}. Each nonrespondent gets all covariates of one respondent, the
#' donor, drawn with probability proportional to the odds of nonresponse given the covariates (and
#' to the sampling weight). The outcome is then drawn given these covariates. The data need a row
#' for each nonrespondent. Covariates that are observed for some nonrespondents are not used. In 600
#' simulated samples of 1500 units the means of imputed outcomes and covariates differed from those of
#' the nonrespondents by less than 0.01 on average. Respondents' means differed by up to 1.1.
#'
#' \strong{Not proper multiple imputation.} All draws use the same estimated coefficients. The
#' variation between the \code{M} data sets does not contain the uncertainty of the coefficients,
#' and Rubin's rules give standard errors that are too small. For the mean use the result of
#' \code{\link{nmar}}, for other statistics \code{\link{nmar_replicate}}.
#'
#' The values are on the scale of the outcome in the formula: with \code{log(y)} apply
#' \code{exp()} to them.
#'
#' @param object Result of \code{\link{nmar}} with \code{\link{method_exptilt}} or
#'   \code{\link{method_selection}}.
#' @param M Number of values for each nonrespondent.
#' @param covariates \code{"observed"}: use the covariates of the nonrespondents. \code{"impute"}:
#'   impute them too, see Details.
#' @param seed Seed of the random numbers.
#' @return A data frame with one row for each nonrespondent and imputation: \code{row} (row of the
#'   data), \code{imp} (1 to \code{M}), \code{y} (outcome), the covariates of the formula and, if
#'   these are imputed, \code{donor_row} (row of the donor, for its other variables).
#' @references
#' Pfeffermann, D., and Sikov, A. (2011). Imputation and estimation under nonignorable
#' nonresponse in household surveys with missing covariate information. Journal of Official
#' Statistics, 27(2), 181--209.
#' @seealso \code{\link{predict.nmar_result_method}} for expected values
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(500), x2 = rnorm(500))
#' d$y <- 1 + d$x1 + d$x2 + rnorm(500)
#' d$y[runif(500) > plogis(1.5 - 0.5 * d$y)] <- NA
#' fit <- nmar(y ~ x1 + x2 | x2, d, method = method_exptilt())
#' i <- nmar_impute(fit, M = 1, seed = 1)
#' d$y[i$row] <- i$y
#' mean(d$y)
#'
#' # Nothing is known about nonrespondents but the population totals
#' d <- data.frame(x1 = rnorm(2000), x2 = rnorm(2000))
#' d$y <- 1 + d$x1 + d$x2 + rnorm(2000)
#' totals <- c("(Intercept)" = 2000, x1 = sum(d$x1), x2 = sum(d$x2))
#' nonrespondent <- runif(2000) > plogis(1.5 - 0.5 * d$y)
#' colMeans(d[nonrespondent, ])
#' d[nonrespondent, ] <- NA
#' fit <- nmar(y ~ x1 + x2 | x2, d, method = method_selection(totals = totals))
#' i <- nmar_impute(fit, M = 5, covariates = "impute", seed = 1)
#' head(i)
#' colMeans(i[c("x1", "x2", "y")])
#' @keywords tool
#' @export
nmar_impute <- function(object, M = 5L, covariates = c("observed", "impute"),
                        seed = NULL) {
  covariates <- match.arg(covariates)
  object <- .as_ps(object, "nmar_impute()", .tool_engines$draws)
  .need_converged(object)
  d <- object$d
  nr <- object$nr
  xi <- unname(object$xi)
  if (nr$n == 0L) stop("The data contain no rows for nonrespondents.")
  if (covariates == "observed" && !nr$cov_obs) {
    stop("Covariates are not observed for all nonrespondents; ",
         "use covariates = \"impute\".")
  }
  idx <- rep(seq_len(nr$n), M)
  .with_seed(seed, {
    out <- data.frame(row = .data_rows(object, nr$rows[idx]), imp = rep(seq_len(M), each = nr$n))
    if (covariates == "observed") {
      out$y <- .rdraw(xi, d, nr$X[idx, , drop = FALSE], nr$V[idx, , drop = FALSE], "Rc")
      out <- .add_covariates(out, object, nr$rows[idx])
    } else {
      pz <- .p_z0(xi, d)
      don <- sample.int(length(pz), nr$n * M, replace = TRUE, prob = pz)
      out$y <- .rdraw(xi, d, d$X[don, , drop = FALSE], d$V[don, , drop = FALSE], "Rc")
      out <- .add_covariates(out, object, d$rows[don])
      out$donor_row <- .data_rows(object, d$rows[don])
    }
    out
  })
}

# Add the variables of both formulas from rows `i` of the data of an nmar() fit. Names that
# `out` already has get a number.
.add_covariates <- function(out, object, i) {
  if (is.null(object$engine)) return(out)
  v <- unique(unlist(lapply(object$terms[c("outcome", "response")], all.vars)))
  z <- object$data[i, intersect(v, names(object$data)), drop = FALSE]
  names(z) <- utils::tail(make.unique(c(names(out), "donor_row", names(z))), ncol(z))
  rownames(z) <- NULL
  cbind(out, z)
}
