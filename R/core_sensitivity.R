# Sensitivity to the exclusion restriction ---------------------------------

# Standard deviation of the part of each column of M not explained by the
# matrix Z, with weights w.
.partial_sd <- function(M, Z, w) {
  M <- as.matrix(M)
  e <- if (ncol(Z)) as.matrix(stats::lm.wfit(Z, M, w)$residuals) else M
  stats::setNames(sqrt(colSums(w * e^2) / sum(w)), colnames(M))
}

# Refit with direct effects `delta`; imputation expectations by quadrature.
.refit_delta <- function(object, delta, start) {
  o <- object
  o$imputation <- "mean"
  o$delta <- delta
  o$d$dX <- .delta_x(delta, o$d)
  fit <- tryCatch(.fit_core(o$d, o$control, unname(start)),
                  error = function(e) list(xi = unname(start), converged = FALSE))
  suppressWarnings(.finish_fit(o, fit))
}

#' Sensitivity to violations of the exclusion restriction
#'
#' The effect of the outcome on response, \eqn{\gamma_y}, is identified by the
#' assumption that some covariates of the outcome model have no direct effect
#' on response. This function replaces the assumption by fixed direct effects
#' \eqn{\delta = \kappa b}, re-estimates the model for a range of
#' \eqn{\kappa}, and reports how the estimates change.
#'
#' \strong{Direction.} By default \eqn{b} contains the coefficients of the
#' excluded covariates \eqn{x_e} in the regression of \eqn{y} on \eqn{v} and
#' \eqn{x_e} with the weights of the calibration Jacobian. The direct effect
#' \eqn{\delta' x_e} is then \eqn{\kappa} per unit of \eqn{y} predicted by
#' \eqn{x_e}, so \eqn{\kappa} has the scale of \eqn{\gamma_y}. This is the
#' only direction in which the J test has no power, so the data do not help to
#' choose \eqn{\kappa}. To first order \eqn{\hat\gamma_y} changes by
#' \eqn{-\kappa}. At the value where it is zero, response depends on
#' covariates only (missing at random). Hence \eqn{\kappa} between 0 and the
#' original \eqn{\hat\gamma_y} attributes part of the outcome effect to the
#' covariates; values of the opposite sign mean that it was understated.
#'
#' \strong{Scale of proxy pattern-mixture analysis.} Along the default direction,
#' the response model depends on \eqn{y} and on its best predictor \eqn{b'x_e}
#' only, given \eqn{v}. This is the assumption of proxy pattern-mixture analysis
#' (PPMA; Andridge and Little, 2011), whose sensitivity parameter is
#' \eqn{\phi = \gamma_y / (\gamma_y + \kappa \rho)}, where \eqn{\rho} is the
#' ratio of the standard deviations of \eqn{b'x_e} and \eqn{y} among
#' respondents, given \eqn{v}. \eqn{\phi = 1} is the exclusion restriction
#' (\eqn{\kappa = 0}) and \eqn{\phi = 0} is response at random. PPMA reports the
#' estimates over this range with \eqn{\phi = 0.5} as a compromise; this is the
#' default here. The range does not cover an understated outcome effect
#' (\eqn{\kappa} of the opposite sign); use \code{kappa} for that. It is narrow
#' when \eqn{\hat\gamma_y} is close to zero, whatever its standard error.
#'
#' \strong{Inference.} The standard errors treat \eqn{\delta} as known. If the
#' true value lies in the range of \code{kappa}, the union of the intervals has
#' at least the nominal coverage asymptotically (Conley, Hansen and Rossi,
#' 2012). The range must come from subject knowledge. As an aid, the strength
#' of the direct effect (standard deviation in the linear predictor, given
#' \eqn{v}) is reported next to that of the terms of the response model.
#'
#' @param object A \code{ps_nmar} fit without \code{delta}; not available for
#'   \code{method = "mle"}.
#' @param kappa Values of \eqn{\kappa}, in place of \code{phi}. Zero is always
#'   included. With \code{covariates}, the default is a grid of nine values
#'   between \eqn{-K} and \eqn{K}, where \eqn{K} is the larger of
#'   \eqn{|\kappa_0|}, the value at which \eqn{\hat\gamma_y = 0}, and
#'   \eqn{2 se(\hat\gamma_y)}.
#' @param covariates Names of the excluded covariates (columns of the model
#'   matrix) allowed to have a direct effect; the others keep
#'   \eqn{\delta_j = 0}. Default: all.
#' @param direction Optional named vector used in place of \eqn{b}, for example
#'   \code{c(age = 0.01)}; \code{kappa} must then be given.
#' @param reference Optional value of the population mean. The values of
#'   \eqn{\kappa} closest to zero at which the estimate and its confidence
#'   interval reach it are reported (by interpolation).
#' @param level Confidence level.
#' @param phi Values of \eqn{\phi} in [0, 1]; the default is
#'   \code{c(0, 0.25, 0.5, 0.75, 1)}. Only for the default direction.
#' @return Object of class \code{"ps_sensitivity"}: \code{path} (one row per
#'   \eqn{\kappa}: \code{phi} (\code{NA} outside [0, 1]), estimates, standard
#'   errors, \eqn{\hat\gamma_y}, J test, \code{strength}), \code{ppma} (results
#'   at \eqn{\phi = 0, 0.5, 1}), \code{rho}, \code{direction}, \code{union} (union of the
#'   intervals), \code{mar} (results at \eqn{\hat\gamma_y = 0}),
#'   \code{reference}, \code{benchmark} (strength of the terms of the response
#'   model) and \code{local} (derivatives of the estimates with respect to each
#'   \eqn{\delta_j} at zero).
#' @references
#' Andridge, R. R. and Little, R. J. A. (2011). Proxy pattern-mixture analysis
#' for survey nonresponse. \emph{Journal of Official Statistics}, 27, 153-180.
#'
#' Conley, T. G., Hansen, C. B. and Rossi, P. E. (2012). Plausibly exogenous.
#' \emph{Review of Economics and Statistics}, 94(1), 260-272.
#' @seealso \code{\link{ps_diagnostics}}; argument \code{delta} of
#'   \code{\link{ps_nmar}} for a single value.
#' @examples
#' set.seed(1)
#' n <- 1000
#' d <- data.frame(age = runif(n, 25, 64), hh = 1 + rpois(n, 1.5))
#' d$y <- 7 + 0.03 * d$age - 0.1 * d$hh + rnorm(n, 0, 0.4)
#' totals <- colSums(model.matrix(~ age + hh, d))
#' d$y[runif(n) > plogis(6.3 - 0.8 * d$y + 0.1 * d$hh)] <- NA
#' fit <- ps_nmar(y ~ age + hh, ~ hh, data = d, pop_totals = totals)
#' s <- ps_sensitivity(fit)
#' s
#' plot(s)
#' ps_sensitivity(fit, kappa = c(-0.2, 0.2))
#' @noRd
ps_sensitivity <- function(object, kappa = NULL, covariates = NULL,
                           direction = NULL, reference = NULL, level = 0.95,
                           phi = NULL) {
  if (!inherits(object, "ps_nmar")) stop("`object` must be a ps_nmar fit.")
  .need_converged(object)
  d <- object$d
  if (d$method == "mle") stop("Not available for method = \"mle\".")
  if (!is.null(object$delta)) stop("Use a fit without `delta`.")
  if (!is.null(phi)) {
    if (!is.null(kappa)) stop("Give `kappa` or `phi`, not both.")
    if (!is.null(covariates) || !is.null(direction)) {
      stop("`phi` is defined for the default direction only; use `kappa`.")
    }
    if (!is.numeric(phi) || !length(phi) || anyNA(phi) || any(phi < 0 | phi > 1)) {
      stop("`phi` must lie in [0, 1].")
    }
  }
  if (!is.null(reference) && (!is.numeric(reference) || length(reference) != 1L ||
                              !is.finite(reference))) {
    stop("`reference` must be a single number.")
  }
  nx <- length(object$xi)
  gy <- object$xi[[nx]]
  sg <- if (is.null(object$vcov)) NA_real_ else sqrt(object$vcov[nx, nx])

  # ---- direction ----
  b <- .first_stage(object)$coef
  b <- b[names(b) %in% colnames(d$X)]
  full <- is.null(direction) && (is.null(covariates) || setequal(covariates, names(b)))
  if (is.null(direction)) {
    if (!length(b)) stop("No excluded covariate in the outcome model.")
    if (is.null(covariates)) covariates <- names(b)
    bad <- setdiff(covariates, names(b))
    if (length(bad)) {
      stop("Not among the excluded covariates (", paste(names(b), collapse = ", "),
           "): ", paste(bad, collapse = ", "), ".")
    }
    dir <- b[covariates]
  } else {
    if (!is.null(covariates)) stop("Give `covariates` or `direction`, not both.")
    if (is.null(kappa)) stop("`kappa` is required with `direction`.")
    .delta_x(direction, d)
    dir <- direction
  }
  z <- stats::qt((1 + level) / 2, .des_df(object$design))
  has_J <- d$method != "mip" && ncol(object$cal$C) > d$Q + 1L
  row <- function(o, k) {
    J <- if (has_J && o$converged) .j_test(o) else list(J = NA_real_, p.value = NA_real_)
    e <- o$estimates[1:3]
    s <- unname(o$se[1:3])
    c(kappa = k, gamma_y = o$xi[[nx]],
      se_gamma_y = if (is.null(o$vcov)) NA_real_ else sqrt(o$vcov[nx, nx]),
      e, se_Y1 = s[1L], se_Y2 = s[2L], se_Y3 = s[3L], J = J$J, p_J = J$p.value,
      converged = o$converged)
  }
  o0 <- .refit_delta(object, 0 * dir, object$xi)

  # ---- strength of the direct effect and of the response-model terms ----
  a <- .a_obs(unname(object$xi), d)
  s <- .split(unname(object$xi), d)
  Xd <- d$X[, names(dir), drop = FALSE]
  unit <- unname(.partial_sd(drop(Xd %*% dir), d$V, a))
  bm <- vapply(seq_len(d$Q), function(j) {
    abs(s$gV[j]) * .partial_sd(d$V[, j], d$V[, -j, drop = FALSE], a)
  }, 0)
  names(bm) <- colnames(d$V)
  bm <- c(bm[names(bm) != "(Intercept)"],
          stats::setNames(abs(gy) * .partial_sd(d$y, d$V, a), object$ynm))

  # ---- gamma_y = 0: response at random ----
  mar <- NULL
  sc <- if (is.null(direction)) 1 else
    unname(.partial_sd(drop(d$X[, names(b), drop = FALSE] %*% b), d$V, a)) / unit
  size <- max(abs(gy), sg, na.rm = TRUE)
  k0 <- 0
  o <- o0
  k1 <- 0.1 * size * sc * if (gy < 0) -1 else 1
  if (abs(gy) < 1e-7 * size) mar <- row(o0, 0) else for (i in 1:20) {
    o1 <- .refit_delta(object, k1 * dir, o$xi)
    if (!o1$converged) break
    g0 <- o$xi[[nx]]
    g1 <- o1$xi[[nx]]
    if (abs(g1) < 1e-7 * size) {
      mar <- row(o1, k1)
      break
    }
    k2 <- k1 - g1 * (k1 - k0) / (g1 - g0)
    if (!is.finite(k2) || abs(k2) > 10 * size * sc) break
    k0 <- k1
    o <- o1
    k1 <- k2
  }

  # ---- scale of proxy pattern-mixture analysis ----
  rho <- NA_real_
  at_phi <- function(f) {                        # kappa with phi(kappa) = f
    if (f == 1) return(0)
    if (f == 0) return(mar[["kappa"]])
    gap <- function(k) {
      o <- .refit_delta(object, k * dir, o0$xi)
      if (!o$converged) return(NA_real_)
      (1 - f) * o$xi[[nx]] - f * k * rho
    }
    k0 <- 0
    g0 <- (1 - f) * gy
    k1 <- (1 - f) * gy / (f * rho + (1 - f) * gy / mar[["kappa"]])
    for (i in 1:20) {
      g1 <- gap(k1)
      if (!is.finite(g1)) return(NA_real_)
      if (abs(g1) < 1e-8 * abs(gy)) break
      k2 <- k1 - g1 * (k1 - k0) / (g1 - g0)
      k0 <- k1
      g0 <- g1
      k1 <- k2
    }
    k1
  }
  scale_ok <- full && !is.null(mar) && mar[["kappa"]] != 0
  if (full) {
    rho <- unname(.partial_sd(drop(Xd %*% dir), d$V, d$w) / .partial_sd(d$y, d$V, d$w))
  }
  if (!is.null(phi) && !scale_ok) {
    stop("`phi` is not available: no solution with gamma_y = 0 was found.")
  }

  # ---- grid ----
  if (is.null(kappa)) {
    if (scale_ok) {
      if (is.null(phi)) phi <- c(0, 0.25, 0.5, 0.75, 1)
      kappa <- vapply(phi, at_phi, 0)
      if (anyNA(kappa)) {
        warning("No solution for phi = ", paste(phi[is.na(kappa)], collapse = ", "),
                ".", call. = FALSE)
        kappa <- kappa[!is.na(kappa)]
      }
    } else {
      K <- max(if (is.null(mar)) abs(gy) else abs(mar[["kappa"]]), 2 * sg,
               na.rm = TRUE)
      kappa <- seq(-K, K, length.out = 9L)
    }
  }
  if (!is.numeric(kappa) || any(!is.finite(kappa))) stop("`kappa` must be finite.")
  kappa[abs(kappa) < 1e-12 * max(abs(kappa))] <- 0
  kappa <- sort(unique(c(0, kappa)))

  # ---- path, followed outwards from kappa = 0 ----
  rows <- list(row(o0, 0))
  for (sgn in c(-1, 1)) {
    ks <- kappa[sign(kappa) == sgn]
    k1 <- 0
    x1 <- unname(o0$xi)
    slope <- NULL
    for (k in ks[order(abs(ks))]) {
      st <- if (is.null(slope)) x1 else x1 + (k - k1) * slope
      o <- .refit_delta(object, k * dir, st)
      if (!o$converged) o <- .refit_delta(object, k * dir, x1)
      rows <- c(rows, list(row(o, k)))
      if (o$converged) {
        slope <- (unname(o$xi) - x1) / (k - k1)
        x1 <- unname(o$xi)
        k1 <- k
      }
    }
  }
  path <- as.data.frame(do.call(rbind, rows))
  path <- path[order(path$kappa), ]
  rownames(path) <- NULL
  path$converged <- path$converged == 1
  if (any(!path$converged)) {
    warning("No solution for kappa = ",
            paste(signif(path$kappa[!path$converged], 3), collapse = ", "), ".",
            call. = FALSE)
  }
  path$strength <- abs(path$kappa) * unit
  to_phi <- function(k, g) {
    f <- ifelse(k == 0, 1, g / (g + k * rho))
    f[!is.finite(f) | f < -1e-6 | f > 1 + 1e-6] <- NA
    f[abs(f) < 1e-6] <- 0
    f[abs(f - 1) < 1e-6] <- 1
    f
  }
  path$phi <- to_phi(path$kappa, path$gamma_y)
  path <- path[c("kappa", "phi", setdiff(names(path), c("kappa", "phi")))]
  ppma <- NULL
  if (scale_ok) {
    kh <- at_phi(0.5)
    half <- if (is.na(kh)) NULL else .refit_delta(object, kh * dir, o0$xi)
    ppma <- as.data.frame(rbind(mar, if (!is.null(half)) row(half, kh), row(o0, 0)))
    ppma <- cbind(phi = c(0, if (!is.null(half)) 0.5, 1),
                  ppma[c("kappa", "gamma_y", "Y1", "Y2", "Y3", "se_Y1", "se_Y2", "se_Y3")])
    rownames(ppma) <- NULL
  }

  # ---- union of the intervals ----
  E <- c("Y1", "Y2", "Y3")
  un <- t(vapply(E, function(e) {
    v <- path[[e]]
    u <- path[[paste0("se_", e)]]
    if (all(is.na(v))) return(rep(NA_real_, 4L))
    if (all(is.na(u))) return(c(range(v, na.rm = TRUE), NA, NA))
    c(min(v, na.rm = TRUE), max(v, na.rm = TRUE), min(v - z * u, na.rm = TRUE),
      max(v + z * u, na.rm = TRUE))
  }, numeric(4L)))
  colnames(un) <- c("min", "max", "lower", "upper")

  # ---- reference value ----
  ref <- NULL
  if (!is.null(reference)) {
    hit <- function(k, v) {                      # crossing closest to zero
      i <- is.finite(v)
      if (sum(i) < 2L) return(NA_real_)
      k <- k[i]
      f <- stats::splinefun(k, v[i] - reference, method = "natural")
      g <- sort(unique(c(k, seq(min(k), max(k), length.out = 401L))))
      j <- which(diff(sign(f(g))) != 0)
      if (!length(j)) return(NA_real_)
      r <- vapply(j, function(m) stats::uniroot(f, g[m + 0:1], tol = 1e-10)$root, 0)
      r[which.min(abs(r))]
    }
    ref <- t(vapply(E, function(e) {
      v <- path[[e]]
      u <- z * path[[paste0("se_", e)]]
      i0 <- which(path$kappa == 0)
      ci <- if (isTRUE(abs(v[i0] - reference) <= u[i0])) 0 else {
        r <- c(hit(path$kappa, v - u), hit(path$kappa, v + u))
        if (all(is.na(r))) NA_real_ else r[which.min(abs(r))]
      }
      c(estimate = hit(path$kappa, v), interval = ci)
    }, numeric(2L)))
  }

  # ---- local derivatives with respect to every delta_j ----
  nb <- names(b)
  sdj <- .partial_sd(d$X[, nb, drop = FALSE], d$V, a)
  loc <- t(vapply(nb, function(j) {
    h <- 1e-3 / sdj[[j]]
    f <- function(e) .refit_delta(object, stats::setNames(e, j), object$xi)$estimates[1:3]
    (f(h) - f(-h)) / (2 * h)
  }, numeric(3L)))
  dimnames(loc) <- list(nb, E)

  out <- list(path = path, ppma = ppma, rho = rho, direction = dir,
              custom = !is.null(direction),
              gamma_y = c(estimate = gy, se = sg), union = un, mar = mar,
              reference = ref, reference_value = reference,
              strength_unit = unit, benchmark = bm,
              local = cbind(b = b, partial_sd = sdj, loc), level = level,
              ynm = object$ynm, estimates = object$estimates)
  class(out) <- "ps_sensitivity"
  out
}

#' @exportS3Method
#' @noRd
print.ps_sensitivity <- function(x, digits = 4L, ...) {
  cat("Sensitivity to the exclusion restriction\n\n")
  cat("Direct effects on response: delta = kappa * (",
      paste0(names(x$direction), " = ", signif(x$direction, 3L), collapse = ", "),
      ")\n", sep = "")
  if (!x$custom) {
    cat("kappa is the direct effect per unit of ", x$ynm, " predicted by these ",
        "covariates;\ncompare gamma_y = ", signif(x$gamma_y[[1L]], 3L), " (SE ",
        signif(x$gamma_y[[2L]], 2L), ") at kappa = 0.\n", sep = "")
  }
  p <- x$path
  z <- stats::qnorm((1 + x$level) / 2)
  has <- vapply(c("Y1", "Y2", "Y3"), function(e) any(is.finite(p[[e]])), TRUE)
  if (any(p$kappa != 0 & is.finite(p$phi))) {
    cat("phi is the scale of proxy pattern-mixture analysis: 1 = no direct effect ",
        "(exclusion\nrestriction), 0 = no effect of ", x$ynm, " (response at random); ",
        "NA outside [0, 1].\n", sep = "")
  } else p$phi <- NA
  tab <- data.frame(kappa = signif(p$kappa, 3L), phi = round(p$phi, 2L),
                    gamma_y = signif(zapsmall(p$gamma_y, 7L), 3L),
                    Y1 = signif(p$Y1, digits + 1L),
                    lower = signif(p$Y1 - z * p$se_Y1, digits + 1L),
                    upper = signif(p$Y1 + z * p$se_Y1, digits + 1L))
  if (has[["Y2"]]) tab$Y2 <- signif(p$Y2, digits + 1L)
  if (has[["Y3"]]) tab$Y3 <- signif(p$Y3, digits + 1L)
  if (any(is.finite(p$J))) {
    tab$J <- signif(p$J, 3L)
    tab$p_J <- signif(p$p_J, 2L)
  }
  tab$strength <- signif(p$strength, 2L)
  if (all(is.na(tab$phi))) tab$phi <- NULL
  cat("\n")
  print(tab, row.names = FALSE)
  cat("\nUnion of the ", 100 * x$level, "% intervals over this range:\n", sep = "")
  print(signif(x$union[has, c("lower", "upper"), drop = FALSE], digits + 1L))
  in_path <- !is.null(x$ppma) &&
    all(vapply(x$ppma$phi, function(f) any(abs(p$phi - f) < 1e-4, na.rm = TRUE), TRUE))
  if (!is.null(x$ppma) && !in_path) {
    cat("\nEstimates at phi = 0 (response at random), 0.5 and 1 (exclusion ",
        "restriction):\n", sep = "")
    m <- t(as.matrix(x$ppma[names(has)[has]]))
    colnames(m) <- paste0("phi=", x$ppma$phi)
    print(signif(m, digits + 1L))
  } else if (is.null(x$ppma) && !is.null(x$mar)) {
    m <- x$mar
    cat("\nResponse at random (gamma_y = 0) at kappa = ", signif(m[["kappa"]], 3L),
        ": ", paste0(names(has)[has], " = ", signif(m[names(has)[has]], digits + 1L),
                     collapse = ", "), "\n", sep = "")
  }
  if (!is.null(x$reference)) {
    cat("\nkappa at which the reference value ", format(x$reference_value),
        " is reached (NA: not in this range):\n", sep = "")
    print(signif(x$reference[has, , drop = FALSE], 3L))
  }
  cat("\nstrength: SD of the direct effect in the linear predictor, given the ",
      "response-model\ncovariates. For comparison: ",
      paste0(names(x$benchmark), " ", signif(x$benchmark, 2L), collapse = ", "),
      ".\n", sep = "")
  cat("\nChange of the estimates if one covariate has a direct effect of ",
      "strength 0.1:\n", sep = "")
  l <- x$local[, c("Y1", "Y2", "Y3"), drop = FALSE] * 0.1 / x$local[, "partial_sd"]
  print(signif(l[, has, drop = FALSE], 3L))
  invisible(x)
}

#' Plot a sensitivity analysis
#'
#' Estimate and pointwise confidence band as a function of \eqn{\kappa}. The
#' circle marks the original assumption (\eqn{\kappa = 0}), the triangle the
#' value at which response is at random (\eqn{\hat\gamma_y = 0}), if it lies in
#' the range. For the default direction the upper axis shows \eqn{\phi}.
#'
#' @param x A \code{ps_sensitivity} object.
#' @param estimator \code{"Y1"}, \code{"Y2"} or \code{"Y3"}.
#' @param xlab,ylab Axis labels.
#' @param col Colour of the line; the band uses a lighter shade.
#' @param ... Further arguments of \code{\link[graphics]{plot.default}}.
#' @return \code{x}, invisibly.
#' @exportS3Method
#' @noRd
plot.ps_sensitivity <- function(x, estimator = c("Y1", "Y2", "Y3"),
                                xlab = expression(kappa), ylab = NULL,
                                col = "#1f5a99", ...) {
  estimator <- match.arg(estimator)
  p <- x$path[is.finite(x$path[[estimator]]), ]
  if (!nrow(p)) stop(estimator, " is not available.")
  z <- stats::qnorm((1 + x$level) / 2)
  y <- p[[estimator]]
  u <- z * p[[paste0("se_", estimator)]]
  if (is.null(ylab)) ylab <- paste("Population mean,", estimator)
  yl <- range(y - u, y + u, x$reference_value, na.rm = TRUE)
  graphics::plot(p$kappa, y, type = "n", ylim = yl, xlab = xlab, ylab = ylab, ...)
  graphics::polygon(c(p$kappa, rev(p$kappa)), c(y - u, rev(y + u)), border = NA,
                    col = grDevices::adjustcolor(col, 0.18))
  if (!is.null(x$reference_value)) {
    graphics::abline(h = x$reference_value, lty = 2, col = "grey40")
  }
  f <- if (is.null(x$ppma)) NULL else which(is.finite(p$phi))
  if (length(f) > 1L) {
    graphics::axis(3L, at = p$kappa[f], labels = round(p$phi[f], 2L))
    graphics::mtext(expression(phi), side = 3L, line = 1.9)
  }
  graphics::lines(p$kappa, y, lwd = 2, col = col)
  graphics::points(0, y[p$kappa == 0], pch = 19, col = col)
  m <- x$mar
  if (!is.null(m) && m[["kappa"]] >= min(p$kappa) - 1e-8 &&
      m[["kappa"]] <= max(p$kappa) + 1e-8) {
    graphics::points(m[["kappa"]], m[[estimator]], pch = 17, col = col)
  }
  invisible(x)
}
