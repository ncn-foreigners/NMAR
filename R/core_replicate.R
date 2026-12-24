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
      stop("All weights are 1 and no design is given: the sample is the ",
           "population. Use sampling = \"wr\", weights or a design in ps_nmar().")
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
    nr$V <- nr$V[k0, , drop = FALSE]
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

#' Replicate estimates and a design object with nonresponse-adjusted weights
#'
#' Repeats the estimation for every set of replicate weights of the survey
#' design. The result contains replicate standard errors and a replicate design
#' object for the respondents whose weights \eqn{w_i / \hat p_i} include the
#' adjustment for nonignorable nonresponse, for use with any function of the
#' \pkg{survey} package.
#'
#' @details
#' \strong{Replicates.} The replicate weights come from \code{replicates}, from
#' the design of the fit if it has any, or from
#' \code{survey::as.svrepdesign()}. The package \pkg{svrep} offers further
#' methods for \code{replicates}, e.g. \code{as_bootstrap_design()} (Rao-Wu-Yue-
#' Beaumont bootstrap for multistage and unequal probability designs),
#' \code{as_gen_boot_design()} and \code{as_fays_gen_rep_design()} (generalised
#' replication for any quadratic variance estimator, e.g. for systematic
#' samples) and \code{as_sdr_design()}. In every replicate all steps are
#' repeated: outcome model, response model, totals of the sample and
#' calibration factors. Negative replicate weights are not allowed; see
#' \code{svrep::rescale_replicates()}.
#'
#' \strong{Estimated totals.} Totals of the sample are recomputed with the
#' replicate weights. Totals from another survey are perturbed in \eqn{K}
#' randomly chosen replicates by the scaled eigenvectors of their covariance
#' matrix (Fuller, 1998), as in \code{svrep::calibrate_to_estimate()}.
#'
#' \strong{Finite population correction.} Replicate weights that contain a
#' finite population correction miss a part of the response variance (see
#' \code{\link{ps_nmar}}). With \code{response_phase = TRUE} (the default if
#' this part is not zero) the factor \eqn{R_i / \hat p_i} of every respondent is
#' multiplied by \eqn{1 \pm e_i} with random signs, where \eqn{e_i} is chosen so
#' that the missing part is added to the replicate variance. This is not
#' available for \code{method = "mip"}.
#'
#' \strong{Standard errors outside this package.} Functions such as
#' \code{survey::svymean()} or \code{survey::svyglm()} applied to the component
#' \code{design} take the estimation of the response probabilities into account.
#' \code{svymean()} divides by the sum of the final weights and \code{Y1} by
#' \eqn{N}; the two agree if there are as many totals as response parameters, or
#' with \code{method = "el"}.
#'
#' @param object A \code{ps_nmar} fit.
#' @param replicates Optional replicate design (class \code{svyrep.design}) with
#'   the rows and weights of the fit.
#' @param refit If FALSE, the parameters of each replicate are obtained by one
#'   Newton step from the full-sample estimates. This is fast and never fails;
#'   the variance agrees with the full refit to first order.
#' @param type Type of replicates for \code{survey::as.svrepdesign()}. The default
#'   is \code{"mrbbootstrap"} (Preston's multistage rescaled bootstrap) for
#'   designs with finite population corrections at several stages, otherwise
#'   \code{"auto"} (a jackknife) for up to 200 PSUs and \code{"subbootstrap"}
#'   for more. The jackknife drops corrections after the first stage and then
#'   understates the variance.
#' @param B Number of bootstrap replicates if \code{type} is a bootstrap.
#' @param response_phase See Details.
#' @param data The data of the fit; by default taken from the design or the call.
#' @param seed Seed for the bootstrap, the choice of replicates for external
#'   totals and the random signs.
#' @param cores Number of cores (Unix only).
#' @param ... Further arguments of \code{survey::as.svrepdesign()}.
#' @return Object of class \code{"ps_replicate"}: \code{estimates}, \code{se} and
#'   \code{vcov} (parameters and Y1, Y2, Y3; imputation by conditional
#'   expectations), \code{replicates} (matrix), \code{n_onestep} (number of
#'   replicates in which the solver failed and the Newton step was used) and
#'   \code{design} (replicate design of the respondents).
#' @references
#' Beaumont, J.-F. and Patak, Z. (2012). On the generalized bootstrap for sample
#' surveys with special attention to Poisson sampling. \emph{International
#' Statistical Review}, 80(1), 127-148.
#'
#' Fuller, W. A. (1998). Replication variance estimation for two-phase samples.
#' \emph{Statistica Sinica}, 8, 1153-1164.
#'
#' Schneider, B. (2026). svrep: Tools for creating, updating, and analyzing survey
#' replicate weights. R package.
#' @examples
#' if (requireNamespace("survey", quietly = TRUE)) {
#'   set.seed(1)
#'   n <- 1000
#'   d <- data.frame(age = runif(n, 25, 64), hh = 1 + rpois(n, 1.5), w = 20,
#'                   psu = rep(1:50, each = 20))
#'   d$y <- 7 + 0.03 * d$age - 0.1 * d$hh + rnorm(n, 0, 0.4)
#'   d$y[runif(n) > plogis(6.3 - 0.8 * d$y + 0.1 * d$hh)] <- NA
#'   des <- survey::svydesign(ids = ~psu, weights = ~w, data = d)
#'   fit <- ps_nmar(y ~ age + hh, ~ hh, des, pop_totals = "sample",
#'                  method = "chang_kott", imputation = "mean")
#'   r <- ps_replicate(fit, refit = FALSE)
#'   r
#'   survey::svymean(~y, r$design)
#'   survey::svyglm(y ~ age, r$design)
#' }
#' @noRd
ps_replicate <- function(object, replicates = NULL, refit = TRUE, type = NULL,
                         B = 500L, response_phase = NULL, data = NULL, seed = NULL,
                         cores = 1L, ...) {
  if (!inherits(object, "ps_nmar")) stop("`object` must be a ps_nmar fit.")
  .need_converged(object)
  if (!requireNamespace("survey", quietly = TRUE)) {
    stop("ps_replicate() needs the package survey.")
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
      fit <- tryCatch(.fit_core(s$d, object$control, xi), error = function(e) NULL)
      if (is.null(fit) || !fit$converged) step <- TRUE else x1 <- fit$xi
    }
    est <- .estimators(x1, s$d, s$nr, "mean")[1:3]
    if (any(s$e != 0) && nr$n && nr$w_obs) {     # respondents as nonrespondents
      m <- .mom_Rc(x1, s$d, s$d$X, s$d$V)$m0
      pz <- .p_z0(x1, s$d)
      Nh <- .N_hat(s$d, s$nr)
      est[2L] <- est[2L] - sum(s$fw * s$e * m) / Nh
      est[3L] <- est[3L] - sum(s$fw * s$e) * sum(pz * m) / Nh
    }
    wt <- numeric(length(a))
    wt[s$ok] <- .a_obs(x1, s$d) * .el_k(x1, s$d)
    list(x = c(x1, est), w = wt, step = step)
  }
  res <- .replicate_streams(nR, one, seed, cores)
  bad <- !vapply(res, is.list, TRUE)
  if (any(bad)) stop("Replicate ", which(bad)[1L], " failed: ", res[[which(bad)[1L]]])
  th <- do.call(rbind, lapply(res, `[[`, "x"))
  est0 <- .estimators(xi, d, nr, "mean")[1:3]
  full <- c(xi, est0)
  colnames(th) <- names(full) <- c(names(object$xi), "Y1", "Y2", "Y3")
  dv <- t(t(th) - full)
  V <- crossprod(dv * sc, dv)
  ns <- sum(vapply(res, `[[`, TRUE, "step"))
  if (refit && ns > 0.05 * nR) {
    warning(ns, " of ", nR, " replicates did not converge; the one-step ",
            "estimate was used.", call. = FALSE)
  }
  w1 <- a * .el_k(xi, d)
  W <- do.call(cbind, lapply(res, `[[`, "w"))
  dr <- survey::svrepdesign(data = data[d$rows, , drop = FALSE], weights = w1,
                            repweights = W, type = "other", scale = rd$scale,
                            rscales = rd$rscales, combined.weights = TRUE,
                            mse = TRUE, degf = rd$df)
  out <- list(estimates = full, se = sqrt(diag(V)), vcov = V, replicates = th,
              linearisation = object$se[1:3], refit = refit,
              n_onestep = if (refit) ns else nR, response_phase = response_phase,
              df = rd$df, label = rd$label, scale = rd$scale, rscales = rd$rscales,
              seed = seed, design = dr)
  class(out) <- "ps_replicate"
  out
}

#' @exportS3Method
#' @noRd
print.ps_replicate <- function(x, digits = 5L, ...) {
  cat("Replicate estimates under NMAR nonresponse: ", x$label, "\n",
      if (x$refit) "All steps repeated in every replicate" else
        "One Newton step per replicate",
      if (x$refit && x$n_onestep) paste0(" (", x$n_onestep, " by one Newton step)"),
      if (x$response_phase) "; response variance added for the sampling fraction",
      ".\n\n", sep = "")
  i <- c("Y1", "Y2", "Y3")
  print(signif(rbind(Estimate = x$estimates[i], `Replicate SE` = x$se[i],
                     `Linearised SE` = unname(x$linearisation)), digits))
  cat("\nResponse model:\n")
  j <- grep("^resp:", names(x$estimates))
  print(signif(cbind(Estimate = x$estimates[j], `Replicate SE` = x$se[j]), digits))
  cat("\n$design: replicate design of the ", nrow(x$design$variables),
      " respondents with the final weights (", x$df, " df).\n", sep = "")
  invisible(x)
}
