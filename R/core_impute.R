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

#' Impute missing outcomes (and covariates) for the nonrespondents
#'
#' Draws imputations from the estimated nonrespondents' distribution
#' \eqn{\hat f_{R^c}(y_i \mid z_i)} (eq. 20). When covariates are not observed
#' for the nonrespondents (or \code{covariates = "impute"}), the covariate
#' vector is first drawn from the respondents' values with probabilities
#' \eqn{\hat P_{Z|0}} (eq. 26).
#'
#' @param object A \code{ps_nmar} fit.
#' @param M Number of imputations.
#' @param covariates \code{"observed"} uses the nonrespondents' covariates
#'   (Scenario 1); \code{"impute"} imputes them (Scenario 2).
#' @param scale \code{"model"} returns imputed values on the modelled outcome
#'   scale, \code{"target"} applies the target transformation.
#' @param seed Optional seed; the caller's random number state is preserved.
#' @return A data frame with one row per nonrespondent and imputation:
#'   \code{row} (row of \code{data}), \code{imp}, \code{y}, and, for imputed
#'   covariates, \code{donor_row} (row of \code{data} of the donor
#'   respondent).
#' @noRd
ps_impute <- function(object, M = 5L, covariates = c("observed", "impute"),
                      scale = c("model", "target"), seed = NULL) {
  covariates <- match.arg(covariates)
  scale <- match.arg(scale)
  .need_converged(object)
  d <- object$d
  nr <- object$nr
  xi <- unname(object$xi)
  if (nr$n == 0L) stop("The data contain no rows for nonrespondents.")
  if (covariates == "observed" && !nr$cov_obs) {
    stop("Covariates are not observed for all nonrespondents; ",
         "use covariates = \"impute\".")
  }
  tf <- if (scale == "target") d$g else identity
  idx <- rep(seq_len(nr$n), M)
  .with_seed(seed, {
    out <- data.frame(row = nr$rows[idx], imp = rep(seq_len(M), each = nr$n))
    if (covariates == "observed") {
      out$y <- tf(.rdraw(xi, d, nr$X[idx, , drop = FALSE],
                         nr$V[idx, , drop = FALSE], "Rc"))
    } else {
      pz <- .p_z0(xi, d)
      don <- sample.int(length(pz), nr$n * M, replace = TRUE, prob = pz)
      out$y <- tf(.rdraw(xi, d, d$X[don, , drop = FALSE],
                         d$V[don, , drop = FALSE], "Rc"))
      out$donor_row <- d$rows[don]
    }
    out
  })
}
