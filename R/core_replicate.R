# Replicate weights ---------------------------------------------------------

# Replicate design with the same rows as the fit.
.rep_design <- function(object, replicates, type, B, data, ...) {
  des <- object$design
  if (!is.null(replicates)) {
    if (!inherits(replicates, "svyrep.design")) {
      stop("`replicates` must be a replicate design (class svyrep.design).")
    }
    return(replicates)
  }
  x <- des$object
  if (inherits(x, "svyrep.design")) return(x)
  if (is.null(x)) {
    if (is.null(des) && .u(object$d) == 1 && all(object$full$w == 1)) {
      stop("All weights are 1 and no design is given: with ", if (is.null(object$engine))
        "sampling = \"fixed\"" else "variance = \"finite\"", " the sample is the population. ",
        "Use ", if (is.null(object$engine)) "sampling = \"wr\"" else
          "variance = \"superpopulation\"", ", weights or a survey design.", call. = FALSE)
    }
    s <- data.frame(psu = if (is.null(des)) seq_len(object$n) else des$psu,
                    st = if (is.null(des)) 1L else
                      des$strat_of_psu[match(des$psu, des$psu_id)],
                    w = object$full$w)
    x <- survey::svydesign(ids = ~psu, strata = ~st, weights = ~w, data = s,
                           nest = TRUE)
  }
  k <- if (inherits(x, "pps")) nrow(x) else length(unique(x$cluster[, 1L]))
  ms <- NCOL(x$fpc$popsize) > 1L                 # corrections at several stages
  if (is.null(type)) {
    type <- if (ms) "mrbbootstrap" else if (k <= 200L) "auto" else "subbootstrap"
  }
  if (grepl("boot", type)) {
    survey::as.svrepdesign(x, type = type, replicates = B, mse = TRUE, ...)
  } else survey::as.svrepdesign(x, type = type, mse = TRUE, ...)
}

# Data of one replicate: factors f (all units) and 1 + e (response phase,
# respondents), totals tot (named).
.rep_data <- function(object, f, e, tot) {
  d <- object$d
  nr <- object$nr
  fR <- f[d$rows] * (1 + e)
  ok <- which(fR > 0)
  s <- function(M) if (is.null(M)) NULL else M[ok, , drop = FALSE]
  d$X <- s(d$X)
  d$V <- s(d$V)
  d$Cmat <- s(d$Cmat)
  d$y <- d$y[ok]
  d$m <- (if (is.null(d$m)) fR else d$m * fR)[ok]
  d$w <- (d$w * fR)[ok]
  d$N <- tot[["(Intercept)"]]
  if (!is.null(d$el_n0)) {
    nR <- length(d$y)
    d$el_n0 <- max(d$N * nR / sum(d$w) - nR, 0)
  }
  if (d$method == "chang_kott") d$Ctot <- unname(tot[d$c_names])
  if (d$method == "calibration") {
    d$Vtot <- unname(tot[colnames(d$V)])
    d$Xt_tot <- unname(tot[d$xt_names])
  }
  d$rows <- seq_along(ok)
  if (nr$n) {
    f0 <- f[nr$rows]
    k0 <- which(f0 > 0)
    nr$X <- nr$X[k0, , drop = FALSE]
    if (!is.null(nr$V)) nr$V <- nr$V[k0, , drop = FALSE]
    nr$w <- (nr$w * f0)[k0]
    nr$n <- length(k0)
    if (d$method == "mip") {
      d$X0 <- nr$X
      d$V0 <- nr$V
      d$m0 <- ((if (is.null(d$m0)) 1 else d$m0) * f0)[k0]
    }
  }
  list(d = d, nr = nr, ok = ok, e = e[ok], fw = (object$d$w * f[object$d$rows])[ok])
}

#' Survey design with NMAR weights, for any statistic of the survey package
#'
#' Repeats the estimation for replicate weights. The result has a replicate design of the
#' respondents with the weights of the fit, so that functions of the package \pkg{survey} give
#' domain means, quantiles or regressions corrected for nonresponse, with standard errors that
#' include the estimation of the response model.
#'
#' @details
#' \strong{Use.} \code{nmar_replicate(fit)$design} is a replicate design. For example,
#' \code{survey::svymean(~ z, design)} is the mean of any variable, and
#' \code{subset(design, region == 1)} a domain. If the formula has \code{log(y)}, the mean of
#' \code{y} itself is \code{survey::svymean(~ y, design)}.
#'
#' The weights need only the response model, not the outcome model. The mean of the outcome with
#' these weights is that of \code{\link{nmar}} for \code{\link{method_calib}},
#' \code{\link{method_el}} and \code{\link{method_selection}} without imputation.
#' \code{\link{method_exptilt}} and imputation use expected values for nonrespondents, so there both
#' means differ slightly; \code{estimates} and \code{se} then have those of \code{nmar()}.
#'
#' \strong{Replicates.} They come from \code{replicates}, from the design of the data if it has
#' replicate weights, or from \code{survey::as.svrepdesign()}. For data frames units are
#' resampled. Totals that come from the sample are computed again in every replicate. Totals of
#' another survey (\code{\link{nmar_totals}}) are changed at random according to their covariance
#' matrix (Fuller, 1998). The package \pkg{svrep} has further methods for \code{replicates}, for
#' example \code{as_bootstrap_design()} and \code{as_gen_boot_design()} (Beaumont and Patak, 2012).
#'
#' \strong{Finite population correction.} Replicate weights with such a correction miss a part of
#' the variance that comes from response. With \code{response_phase = TRUE}, the default if this
#' part is not zero, it is added with random signs. This is not available for
#' \code{method_exptilt()}.
#'
#' @param object Result of \code{\link{nmar}} with \code{\link{method_calib}},
#'   \code{\link{method_el}}, \code{\link{method_exptilt}} or
#'   \code{\link{method_selection}(estimator = "calibration")}. Weights of all sampled units are
#'   needed.
#' @param replicates A replicate design (class \code{svyrep.design}) with the rows and weights of
#'   the data.
#' @param refit If \code{FALSE}, one Newton step replaces the full estimation in each replicate.
#'   This is faster and never fails.
#' @param type Type of the replicates for \code{survey::as.svrepdesign()}. Default:
#'   \code{"mrbbootstrap"} for designs with finite population corrections at several stages,
#'   otherwise \code{"auto"} (a jackknife) for up to 200 clusters and \code{"subbootstrap"} for
#'   more. The standard error of a median needs a bootstrap, not a jackknife.
#' @param B Number of bootstrap samples.
#' @param response_phase See Details.
#' @param data Data frame with the rows of the data of the fit, for statistics of variables that
#'   are not in these data.
#' @param seed Seed of the random numbers. Results do not depend on \code{cores}.
#' @param cores Number of processor cores (one on Windows).
#' @param ... Further arguments of \code{survey::as.svrepdesign()}.
#' @return Object of class \code{"nmar_replicate"}: \code{design} (replicate design of the
#'   respondents), \code{estimates}, \code{se} and \code{vcov} (mean and coefficients),
#'   \code{linearisation} (standard error of \code{nmar()}), \code{replicates} (matrix) and
#'   \code{n_onestep} (replicates without a solution, in which one Newton step was used).
#' @references
#' Beaumont, J.-F., and Patak, Z. (2012). On the generalized bootstrap for sample surveys with
#' special attention to Poisson sampling. International Statistical Review, 80(1), 127--148.
#' \doi{10.1111/j.1751-5823.2011.00166.x}
#'
#' Fuller, W. A. (1998). Replication variance estimation for two-phase samples. Statistica Sinica,
#' 8(4), 1153--1164.
#' @examplesIf requireNamespace("survey", quietly = TRUE)
#' set.seed(1)
#' d <- data.frame(age = runif(1000, 25, 64), size = 1 + rpois(1000, 1.5), w = 20,
#'                 psu = rep(1:50, each = 20))
#' d$income <- exp(7 + 0.03 * d$age - 0.1 * d$size + rnorm(1000, 0, 0.4))
#' d$income[runif(1000) > plogis(6.3 - 0.8 * log(d$income) + 0.1 * d$size)] <- NA
#' des <- survey::svydesign(ids = ~psu, weights = ~w, data = d)
#' fit <- nmar(log(income) ~ age + size | size, des, method = method_calib())
#' r <- nmar_replicate(fit, refit = FALSE)
#' r
#' survey::svymean(~income, r$design)
#' survey::svyby(~income, ~size > 2, r$design, survey::svymean)
#' survey::svyglm(log(income) ~ age, r$design)
#' @keywords tool
#' @export
nmar_replicate <- function(object, replicates = NULL, refit = TRUE, type = NULL,
                         B = 500L, response_phase = NULL, data = NULL, seed = NULL,
                         cores = 1L, ...) {
  object <- .as_ps(object, "nmar_replicate()", .tool_engines$response)
  .need_converged(object)
  if (is.null(data)) data <- object$data
  if (!requireNamespace("survey", quietly = TRUE)) {
    stop("nmar_replicate() needs the package survey.")
  }
  d <- object$d
  nr <- object$nr
  if (d$method == "mle") stop("Not available for method = \"mle\".")
  if (nr$n && !nr$w_obs) stop("The sampling weights of nonrespondents are needed.")
  if (is.null(data)) {
    data <- if (!is.null(object$design$object)) object$design$object else
      tryCatch(eval(object$call$data, parent.frame()), error = function(e) NULL)
  }
  if (.is_design(data)) data <- .read_design(data)$data
  if (is.null(data) || nrow(as.data.frame(data)) != object$n) {
    stop("The data of the fit were not found; supply `data`.")
  }
  data <- as.data.frame(data)
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)

  # ---- replicate factors ----
  x <- .with_seed(seed, .rep_design(object, replicates, type, as.integer(B), data, ...))
  wr <- as.numeric(stats::weights(x, "sampling"))
  keep <- if (is.null(object$design$keep)) seq_len(object$n) else object$design$keep
  nall <- if (is.null(object$design$n_all)) object$n else object$design$n_all
  if (length(wr) != nall ||
      max(abs(wr[keep] / object$full$w - 1)) > 1e-6) {
    stop("The replicate design does not have the rows and weights of the fit.")
  }
  rd <- .des_rep(x, wr, keep)
  F <- rd$F
  if (any(F < 0)) {
    stop("Negative replicate weights; rescale them, e.g. with ",
         "svrep::rescale_replicates().")
  }
  sc <- rd$scale * rd$rscales
  nR <- ncol(F)
  xi <- unname(object$xi)
  a <- .a_obs(xi, d)

  # ---- missing part of the response variance ----
  tgt <- if (is.null(rd$miss)) rep(0, length(a)) else
    pmax(rd$miss[d$rows] * (1 - d$w / a), 0)
  # bootstrap weights scatter around zero; a real correction has a positive mean
  need <- mean(tgt) > 0.01 && mean(rd$miss) > 3 * stats::sd(rd$miss) / sqrt(object$n)
  if (is.null(response_phase)) response_phase <- need
  if (response_phase && d$method == "mip") {
    warning("The missing part of the response variance is not included with ",
            "method = \"mip\".", call. = FALSE)
    response_phase <- FALSE
  }

  # ---- totals ----
  nm <- .cal_names(d)
  if (d$method == "mip") nm <- character(0)
  nm <- unique(c("(Intercept)", nm))
  T0 <- object$pop_totals[nm]
  own <- nm[.is_own(d, nm)]
  if (length(own)) {
    Z <- cbind(object$full$V, object$full$X, object$full$C, "(Intercept)" = 1)
    Z <- Z[, match(own, colnames(Z)), drop = FALSE]
    if (anyNA(Z)) stop("Totals of the sample need the covariates of all sampled units.")
    Town <- crossprod(Z * object$full$w, F)
  }
  Vt <- .tv(d, setdiff(nm, "(Intercept)"))
  rng <- .with_seed(seed + 1L, {
    dT <- matrix(0, length(nm), nR, dimnames = list(nm, NULL))
    if (!is.null(Vt)) {
      ev <- eigen(Vt, symmetric = TRUE)
      k <- which(ev$values > 1e-12 * max(ev$values))
      can <- which(sc > 0)
      if (length(can) < length(k)) stop("Fewer replicates than external totals.")
      j <- can[sample.int(length(can), length(k))]
      dT[, j] <- t(t(ev$vectors[, k, drop = FALSE]) * sqrt(ev$values[k] / sc[j]))
    }
    sg <- if (response_phase) {
      matrix(sample(c(-1, 1), length(a) * nR, TRUE), length(a)) *
        sqrt(tgt / sum(sc))
    }
    list(dT = dT, sg = sg)
  })

  E <- .est_names(object)

  # ---- one Newton step ----
  P <- .sand_parts(xi, d, nr, NULL, FALSE)
  if (is.null(P)) stop("Singular Jacobian: gamma is not identified.")
  qf <- .full_rows(P$qR, P$qRc, d, nr)
  one <- function(r) {
    f <- F[, r]
    e <- if (response_phase) rng$sg[, r] else rep(0, length(a))
    tot <- T0 + rng$dT[, r]
    if (length(own)) tot[own] <- Town[, r]
    s <- .rep_data(object, f, e, tot)
    U <- colSums(qf * (f - 1)) + colSums(P$qD * (f[d$rows] * e))
    x1 <- xi - drop(P$Ai %*% U)
    if (!is.null(P$dT) && d$method != "mip") {
      x1 <- x1 + drop(P$dT[, -1L, drop = FALSE] %*% rng$dT[.cal_names(d), r])
    }
    step <- !refit
    if (refit) {
      fit <- .tool_solve(object, s$d, xi)
      if (!fit$converged) step <- TRUE else x1 <- fit$xi
    }
    k <- if (is.null(object$which)) E else object$which
    est <- if (length(k) == 3L || k != "mean") .estimators(x1, s$d, s$nr, "mean")[1:3] else
      .tool_means(object, x1, s$d, s$nr)
    if (any(s$e != 0) && nr$n && nr$w_obs && length(est) == 3L) {   # respondents as nonrespondents
      m <- .mom_Rc(x1, s$d, s$d$X, s$d$V)$m0
      pz <- .p_z0(x1, s$d)
      Nh <- .N_hat(s$d, s$nr)
      est[2L] <- est[2L] - sum(s$fw * s$e * m) / Nh
      est[3L] <- est[3L] - sum(s$fw * s$e) * sum(pz * m) / Nh
    }
    wt <- numeric(length(a))
    wt[s$ok] <- .a_obs(x1, s$d) * .el_k(x1, s$d)
    list(x = c(x1, est[k]), w = wt, step = step)
  }
  res <- .replicate_streams(nR, one, seed, cores)
  bad <- !vapply(res, is.list, TRUE)
  if (any(bad)) stop("Replicate ", which(bad)[1L], " failed: ", res[[which(bad)[1L]]])
  th <- do.call(rbind, lapply(res, `[[`, "x"))
  est0 <- .tool_means(object, xi, d, nr)
  full <- c(xi, est0)
  colnames(th) <- names(full) <- c(names(object$xi), E)
  dv <- t(t(th) - full)
  V <- crossprod(dv * sc, dv)
  ns <- sum(vapply(res, `[[`, TRUE, "step"))
  if (refit && ns > 0.05 * nR) {
    warning(ns, " of ", nR, " replicates did not converge; the one-step ",
            "estimate was used.", call. = FALSE)
  }
  w1 <- a * .el_k(xi, d)
  W <- do.call(cbind, lapply(res, `[[`, "w"))
  dr <- survey::svrepdesign(data = data[d$rows, , drop = FALSE], weights = unname(w1),
                            repweights = W, type = "other", scale = rd$scale,
                            rscales = rd$rscales, combined.weights = TRUE,
                            mse = TRUE, degf = rd$df)
  out <- list(estimates = full, se = sqrt(diag(V)), vcov = V, replicates = th,
              linearisation = object$se[seq_along(E)], refit = refit,
              n_onestep = if (refit) ns else nR, response_phase = response_phase,
              df = rd$df, label = rd$label, scale = rd$scale, rscales = rd$rscales,
              seed = seed, design = dr)
  class(out) <- "nmar_replicate"
  out
}

#' @exportS3Method
#' @noRd
print.nmar_replicate <- function(x, digits = 5L, ...) {
  cat("Replicate estimates under NMAR nonresponse: ", x$label, "\n",
      if (x$refit) "All steps repeated in every replicate" else
        "One Newton step per replicate",
      if (x$refit && x$n_onestep) paste0(" (", x$n_onestep, " by one Newton step)"),
      if (x$response_phase) "; response variance added for the sampling fraction",
      ".\n\n", sep = "")
  i <- intersect(c("Y1", "Y2", "Y3", "mean"), names(x$estimates))
  print(signif(rbind(Estimate = x$estimates[i], `Replicate SE` = x$se[i],
                     `Linearised SE` = unname(x$linearisation)), digits))
  cat("\nResponse model:\n")
  j <- grep("^resp:", names(x$estimates))
  print(signif(cbind(Estimate = x$estimates[j], `Replicate SE` = x$se[j]), digits))
  cat("\n$design: replicate design of the ", nrow(x$design$variables),
      " respondents with the final weights (", x$df, " df).\n", sep = "")
  invisible(x)
}
