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

#' Parametric bootstrap of the mean
#'
#' Generates new samples from the fitted models and repeats the estimation (Pfeffermann and Sikov,
#' 2011, Section 5). Use it to check the analytic standard errors in small samples.
#'
#' @details
#' \code{"conditional"} draws new outcomes of the respondents and keeps everything else.
#' \code{"unconditional"} draws new outcomes and new response indicators for the whole sample, so
#' the number of respondents varies.
#'
#' \strong{Not the same variance as in \code{\link{nmar}}.} The covariates of the sample are fixed,
#' and clusters and strata are ignored. The bootstrap leaves out the variation between samples, so
#' its standard errors are usually smaller than those of \code{nmar()}. For the full variance with
#' resampling use \code{\link{nmar_replicate}}. The samples come from the fitted models, so the results
#' do not show what happens if these are wrong.
#'
#' @param object Result of \code{\link{nmar}} with \code{\link{method_exptilt}} or
#'   \code{\link{method_selection}(estimator = "calibration")}, without \code{informative = TRUE}.
#' @param B Number of bootstrap samples.
#' @param type See Details. The equations of \code{method_exptilt()} contain the nonrespondents, so for
#'   it only \code{"unconditional"} is available, which is then the default.
#' @param seed Seed of the random numbers. Results do not depend on \code{cores}.
#' @param cores Number of processor cores (one on Windows).
#' @return Object of class \code{"nmar_boot"}: \code{original} (estimate of \code{nmar()}),
#'   \code{mean} and \code{se} of the bootstrap estimates, \code{se_err} (for
#'   \code{"unconditional"}, standard deviation of the estimate minus the mean of the generated
#'   sample), \code{se_par} (coefficients), \code{replicates} (matrix) and \code{n_failed} (samples
#'   without a solution, which are left out).
#' @references
#' Pfeffermann, D., and Sikov, A. (2011). Imputation and estimation under nonignorable
#' nonresponse in household surveys with missing covariate information. Journal of Official
#' Statistics, 27(2), 181--209.
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- 1 + d$x1 + d$x2 + rnorm(300)
#' d$y[runif(300) > plogis(1.5 - 0.5 * d$y)] <- NA
#' fit <- nmar(y ~ x1 + x2 | x2, d, method = method_exptilt())
#' nmar_boot(fit, B = 50, seed = 1)
#' @keywords tool
#' @export
nmar_boot <- function(object, B = 500L, type = c("conditional", "unconditional"),
                    seed = NULL, cores = 1L) {
  object <- .as_ps(object, "nmar_boot()", .tool_engines$outcome)
  type <- if (missing(type) && identical(object$engine, "exptilt")) "unconditional" else
    match.arg(type)
  E <- .est_names(object)
  .need_converged(object)
  .need_noninformative(object, "The parametric bootstrap")
  d <- object$d
  if (!is.null(d$TV)) {
    warning("The parametric bootstrap treats totals from another survey as ",
            "known; see nmar_replicate().", call. = FALSE)
  }
  nr <- object$nr
  xi <- unname(object$xi)
  ctl <- object$control
  if (type == "unconditional" && !nr$w_obs) {
    stop("The unconditional bootstrap needs rows and sampling weights of ",
         "nonrespondents.")
  }
  if (type == "conditional" && d$method == "mip") {
    stop("type = \"conditional\" keeps the nonrespondents fixed; it is not available for ",
         if (is.null(object$engine)) "method = \"mip\"" else "method_exptilt()",
         ", whose equations contain them.", call. = FALSE)
  }
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
  one_est <- function(db, nrb, truth) {
    fit <- .tool_solve(object, db, xi)
    if (!fit$converged) return(NULL)
    est <- if (is.null(object$engine)) .estimators(fit$xi, db, nrb, object$imputation, object$M)[E] else
      .tool_means(object, fit$xi, db, nrb)
    pk <- sum(.a_obs(xi, db) * db$g(db$y)) / db$N
    c(est, pk, sum(db$w * db$g(db$y)) / sum(db$w), truth, nrow(db$X), fit$xi)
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
  ec <- c(E, "Y1_PK")
  colnames(res) <- c(ec, "naive", "truth", "r", names(object$xi))
  if (!is.null(object$engine)) ec <- E
  sdB <- function(x) sqrt(mean((x - mean(x))^2))
  out <- list(
    type = type, B = B, n_ok = sum(ok), n_failed = sum(!ok), seed = seed,
    original = object$estimates[E],
    mean = colMeans(res[, ec, drop = FALSE]),
    se = apply(res[, ec, drop = FALSE], 2L, sdB),
    se_err = if (type == "unconditional") {
      apply(res[, ec, drop = FALSE] - res[, "truth"], 2L, sdB)
    },
    se_par = apply(res[, names(object$xi), drop = FALSE], 2L, sdB),
    replicates = res)
  class(out) <- "nmar_boot"
  out
}
