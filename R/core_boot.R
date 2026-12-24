# Parametric bootstrap (Section 5) -----------------------------------------

# Regenerating respondents' data needs their distribution in the sample; under
# informative sampling only the population model is estimated.
.need_noninformative <- function(object, what) {
  if (isTRUE(object$informative)) {
    stop(what, " generates outcomes from the fitted model and is not ",
         "available with informative = TRUE; use the sandwich standard errors.",
         call. = FALSE)
  }
}

# Complete the nonrespondents' covariates by one draw from P_{Z|0} (eq. 26).
.complete_covariates <- function(object) {
  f <- object$full
  d <- object$d
  nr <- object$nr
  X <- f$X
  V <- f$V
  C <- f$C
  if (nr$n > 0L && (!nr$cov_obs || (d$method == "chang_kott" && is.null(nr$C)))) {
    pz <- .p_z0(unname(object$xi), d)
    don <- sample.int(length(pz), nr$n, replace = TRUE, prob = pz)
    if (!nr$cov_obs) {
      X[nr$rows, ] <- d$X[don, , drop = FALSE]
      V[nr$rows, ] <- d$V[don, , drop = FALSE]
    }
    C[nr$rows, ] <- object$cal$C[don, , drop = FALSE]
  }
  list(X = X, V = V, C = C)
}

#' Parametric bootstrap variance of the mean estimators
#'
#' Implements the bootstrap of Section 5 of Pfeffermann and Sikov (2011).
#' \code{type = "conditional"} regenerates the respondents' outcomes from
#' \eqn{\hat f_R(y \mid z_i)} with their covariates held fixed.
#' \code{type = "unconditional"} imputes missing nonrespondent covariates (one
#' draw, kept fixed), then regenerates outcomes and response for the whole
#' sample; the number of respondents varies. The calibration totals are then
#' the weighted totals of the completed sample, so the bootstrap is conditional
#' on the first-phase sample: it does not measure first-phase sampling
#' variance. Use the sandwich standard errors or \code{\link{ps_replicate}} for
#' that.
#'
#' @param object A \code{ps_nmar} fit.
#' @param B Number of bootstrap replicates.
#' @param type \code{"conditional"} or \code{"unconditional"}.
#' @param imputation,M Imputation settings for Y(2), Y(3).
#' @param seed Optional seed. Every replicate has its own random number stream,
#'   so results do not depend on \code{cores}; the caller's random number state
#'   is preserved.
#' @param cores Number of cores (\code{parallel::mclapply}, Unix only).
#' @return Object of class \code{"ps_boot"}: replicate matrix, bootstrap
#'   means and standard errors (eq. 27, divisor B). For the unconditional
#'   bootstrap, \code{se_err} is the standard deviation of
#'   \eqn{\hat Y_b - \bar Y_b}, where \eqn{\bar Y_b} is the weighted mean of
#'   the target over the completed bootstrap sample. \code{Y1_PK} is the
#'   estimator with the response probabilities held at the original estimates
#'   (no recalibration). Replicates that do not converge are discarded and
#'   counted in \code{n_failed}.
#' @noRd
ps_boot <- function(object, B = 500L, type = c("conditional", "unconditional"),
                    imputation = object$imputation, M = object$M, seed = NULL,
                    cores = 1L) {
  type <- match.arg(type)
  .need_converged(object)
  .need_noninformative(object, "The parametric bootstrap")
  d <- object$d
  if (!is.null(d$TV)) {
    warning("The parametric bootstrap treats totals from another survey as ",
            "known; see ps_replicate().", call. = FALSE)
  }
  nr <- object$nr
  xi <- unname(object$xi)
  ctl <- object$control
  if (type == "unconditional" && !nr$w_obs) {
    stop("The unconditional bootstrap needs rows and sampling weights of ",
         "nonrespondents.")
  }
  if (type == "conditional" && d$method == "mip") {
    stop("The conditional bootstrap is not available for method = \"mip\".")
  }
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
  one_est <- function(db, nrb, truth) {
    fit <- tryCatch(.fit_core(db, ctl, xi), error = function(e) NULL)
    if (is.null(fit) || !fit$converged) return(NULL)
    est <- .estimators(fit$xi, db, nrb, imputation, M)
    pk <- sum(.a_obs(xi, db) * db$g(db$y)) / db$N
    c(est[c("Y1", "Y2", "Y3")], pk, est["naive"], truth, nrow(db$X), fit$xi)
  }
  if (type == "conditional") {
    one <- function(b) {
      db <- d
      db$y <- .rdraw(xi, d, d$X, d$V, "R")
      one_est(db, nr, NA_real_)
    }
  } else {
    cc <- .with_seed(seed, .complete_covariates(object))
    w <- object$full$w
    s <- .split(xi, d)
    Nb <- sum(w)
    vg <- .vg(s, d, cc$X, cc$V)
    lin <- drop(cc$X %*% s$beta)
    pim <- if (d$model == "respondents") .pi_marg(xi, d, cc$X, cc$V)
    one <- function(b) {
      n <- length(w)
      if (d$model == "sample") {
        y <- if (is.null(d$fam)) stats::rnorm(n, lin, s$sigma) else
          d$fam$draw_R(d$fam$linkinv(lin), s$disp)
        Rb <- stats::runif(n) < d$link$p(vg + s$gy * y)
      } else {
        Rb <- stats::runif(n) < pim
        y <- numeric(n)
        for (h in c(TRUE, FALSE)) {
          i <- which(Rb == h)
          y[i] <- .rdraw(xi, d, cc$X[i, , drop = FALSE], cc$V[i, , drop = FALSE],
                         if (h) "R" else "Rc")
        }
      }
      db <- d
      db$X <- cc$X[Rb, , drop = FALSE]
      db$V <- cc$V[Rb, , drop = FALSE]
      db$y <- y[Rb]
      db$w <- w[Rb]
      db$rows <- which(Rb)
      db$N <- Nb
      if (d$method == "calibration") {
        db$Vtot <- colSums(cc$V * w)
        db$Xt_tot <- colSums(cc$X[, d$xt_idx, drop = FALSE] * w)
      } else if (d$method == "chang_kott") {
        db$Cmat <- cc$C[Rb, , drop = FALSE]
        db$Ctot <- colSums(cc$C * w)
      }
      nrb <- list(n = sum(!Rb), rows = which(!Rb),
                  X = cc$X[!Rb, , drop = FALSE], V = cc$V[!Rb, , drop = FALSE],
                  w = w[!Rb], cov_obs = nr$cov_obs, w_obs = TRUE)
      if (d$method == "mip") {
        db$X0 <- nrb$X
        db$V0 <- nrb$V
      }
      one_est(db, nrb, sum(w * d$g(y)) / Nb)
    }
  }
  res <- .replicate_streams(B, one, seed, cores)
  ok <- vapply(res, is.numeric, TRUE)
  if (sum(ok) < 2L) stop("Fewer than two bootstrap replicates converged.")
  if (mean(!ok) > 0.05) {
    warning(sum(!ok), " of ", B, " bootstrap replicates failed and were dropped.",
            call. = FALSE)
  }
  res <- do.call(rbind, res[ok])
  ec <- c("Y1", "Y2", "Y3", "Y1_PK")
  colnames(res) <- c(ec, "naive", "truth", "r", names(object$xi))
  sdB <- function(x) sqrt(mean((x - mean(x))^2))
  out <- list(
    type = type, B = B, n_ok = sum(ok), n_failed = sum(!ok), seed = seed,
    original = object$estimates[c("Y1", "Y2", "Y3")],
    mean = colMeans(res[, ec, drop = FALSE]),
    se = apply(res[, ec, drop = FALSE], 2L, sdB),
    se_err = if (type == "unconditional") {
      apply(res[, ec, drop = FALSE] - res[, "truth"], 2L, sdB)
    },
    se_par = apply(res[, names(object$xi), drop = FALSE], 2L, sdB),
    replicates = res)
  class(out) <- "ps_boot"
  out
}
