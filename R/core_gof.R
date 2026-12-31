# Goodness of fit of the respondents' model (Section 6) ---------------------

# Probability integral transform u_i = F_R(y_i | z_i). Sample route:
# Gauss-Legendre quadrature on [-L, (y_i - mu_i) / sigma] and [-L, L].
.pit <- function(xi, d, L = 10) {
  s <- .split(xi, d)
  mu <- drop(d$X %*% s$beta)
  if (d$model == "respondents") {
    return(d$fam$cdf(d$y, d$fam$linkinv(mu), s$disp))
  }
  vg <- .vg(s, d)
  r <- length(mu)
  K <- length(d$gl$x)
  if (!is.null(d$fam)) {                         # integrate p over u = F_S(y)
    m <- d$fam$linkinv(mu)
    F <- d$fam$cdf(d$y, m, s$disp)
    int_u <- function(b) {
      U <- outer(b / 2, d$gl$x + 1)
      drop(d$link$p(vg + s$gy * d$fam$qf(U, m, s$disp)) %*% d$gl$w) * b / 2
    }
    return(pmin(pmax(int_u(F) / int_u(rep(1, r)), 0), 1))
  }
  int <- function(upper) {
    half <- (upper + L) / 2
    Tn <- (upper - L) / 2 + half * rep(d$gl$x, each = r)
    dim(Tn) <- c(r, K)
    half * drop((d$link$p(vg + s$gy * (mu + s$sigma * Tn)) *
                   stats::dnorm(Tn)) %*% d$gl$w)
  }
  up <- int(pmin(pmax((d$y - mu) / s$sigma, -L), L))
  pmin(pmax(up / int(rep(L, r)), 0), 1)
}

# KS, CM, AD (eq. 30-32) and moment statistics C(3), C(4) (eq. 33-34).
.gof_stats <- function(xi, d) {
  u <- sort(pmin(pmax(.pit(xi, d), 1e-12), 1 - 1e-12))
  r <- length(u)
  i <- seq_len(r)
  out <- c(KS = max(pmax(i / r - u, u - (i - 1) / r)),
           CM = 1 / (12 * r) + sum((u - (2 * i - 1) / (2 * r))^2),
           AD = -r - sum((2 * i - 1) * log(u) +
                           (2 * r + 1 - 2 * i) * log(1 - u)) / r)
  if (!is.null(d$fam)) return(out)
  s <- .split(xi, d)
  e <- (d$y - drop(d$X %*% s$beta)) / s$sigma
  a <- .a_obs(xi, d)
  C <- function(m) sum(a * m) / d$N / sqrt(.var_lin(xi, d, m))
  c(out, C3 = C(e^3), C4 = C(e^4 - 3))
}

# ---- Grouped residuals ---------------------------------------------------

# Groups of (nearly) equal size by fitted value; ties stay together.
.gof_groups <- function(mu, G) {
  q <- unique(stats::quantile(mu, seq(0, 1, length.out = G + 1L), names = FALSE))
  if (length(q) < 4L) stop("Too few distinct fitted values for a grouped test.")
  as.integer(cut(mu, q, include.lowest = TRUE))
}

# Statistics for binary and count outcomes: Hosmer-Lemeshow (sum over groups
# of (O - E)^2 / Var) and, for the Poisson family among respondents, Pearson's
# X^2 / (r - P).
.gof_discrete <- function(xi, d, G) {
  s <- .split(xi, d)
  simple <- d$model == "respondents" && d$fam$name %in% c("binomial", "poisson")
  if (simple) {
    mu <- d$fam$linkinv(drop(d$X %*% s$beta))
    v <- NULL
  } else {
    k <- .kernel(xi, d)
    mu <- rowSums(k$W1 * k$Y)
    v <- rowSums(k$W1 * (k$Y - mu)^2)
  }
  g <- .gof_groups(mu, G)
  O <- rowsum(d$y, g)[, 1L]
  E <- rowsum(mu, g)[, 1L]
  n <- tabulate(g)
  n <- n[n > 0L]
  if (d$fam$name == "binomial") {
    return(c(HL = sum((O - E)^2 / (E * (1 - E / n)))))
  }
  if (!simple) return(c(HL = sum((O - E)^2 / rowsum(v, g)[, 1L])))
  c(HL = sum((O - E)^2 / E),
    Dispersion = sum((d$y - mu)^2 / mu) / (length(mu) - d$P))
}

# Design-based version: Wald test that the weighted sums of y - E_R(y | z) in
# the groups are zero, with the variance of the linearised sums.
.gof_wald <- function(object, G) {
  d <- object$d
  xi <- unname(object$xi)
  k <- .kernel(xi, d)
  m1 <- rowSums(k$W1 * k$Y)
  g <- .gof_groups(m1, G)
  I <- outer(g, sort(unique(g)), `==`) * 1
  m <- .mw(d)
  e <- d$y - m1
  # derivative of E_R(y | z): Cov_R(Y, score of f_R)
  cv <- function(K) rowSums(k$W1 * (k$Y - m1) * K)
  s <- .split(xi, d)
  if (is.null(d$fam)) {
    E <- k$Y - k$mu
    db <- cv(E) / s$sigma^2
    dd <- cv(E^2) / s$sigma^2
  } else {
    db <- cv(d$fam$kb(k$Y, k$mu, k$eta, s$disp))
    dd <- if (d$D) .cb(lapply(d$fam$kd(k$Y, k$mu, k$eta, s$disp), cv))
  }
  dg <- if (d$model == "sample") {
    r <- d$link$r1(k$E)
    cbind(d$V * cv(r), cv(r * k$Y))
  } else matrix(0, length(e), d$Q + 1L)
  J <- cbind(d$X * db, dd, dg)
  P <- .sand_parts(xi, d, object$nr, object$design, object$sampling != "poisson")
  if (is.null(P)) stop("The variance cannot be computed (singular Jacobian).")
  Q <- I * (m * e)
  V <- .theta_row_var(Q, -crossprod(I, m * J), P, d, object$nr, object$design)
  out <- .wald_sum(colSums(Q), V, object$design)
  if (is.null(out)) stop("Too few PSUs for ", G, " groups; reduce `G`.")
  out
}

#' Goodness-of-fit tests of the outcome model
#'
#' Tests whether the models describe the distribution of the outcome among respondents.
#' Only this part of an NMAR model can be checked with the data.
#'
#' @details
#' \strong{Continuous outcomes.} The distribution function among respondents at each outcome
#' should be uniform on (0, 1). The statistics of Kolmogorov and Smirnov (KS), Cramer and von
#' Mises (CM) and Anderson and Darling (AD) measure deviations. For
#' \code{method_selection()} with a normal outcome, C3 and C4 compare the third and fourth
#' moments of the residuals with those of the normal distribution. All p-values come from a
#' parametric bootstrap that repeats the estimation (Pfeffermann and Sikov, 2011).
#'
#' \strong{Binary outcomes and counts.} Respondents are grouped by fitted value, and observed and
#' expected totals are compared (HL; Hosmer and Lemeshow, 1980). For counts and
#' \code{method_exptilt()}, \code{Dispersion} tests the variance of the Poisson model.
#'
#' \strong{Clusters and \code{informative = TRUE}.} The bootstrap needs independent respondents
#' who follow the outcome model in the sample. Otherwise, for \code{informative = TRUE} and for
#' binary outcomes and counts with clusters, the function reports a Wald test of the group totals
#' of the residuals with the variance of the design (Archer and Lemeshow, 2006). It checks the
#' expected values only. For continuous outcomes with clusters the bootstrap ignores the
#' clusters.
#'
#' \strong{What the tests cannot show.} They have no power against an instrument that affects
#' response directly. See \code{\link{nmar_diagnostics}} and \code{\link{nmar_sensitivity}}.
#'
#' @param object Result of \code{\link{nmar}} with \code{\link{method_exptilt}} or
#'   \code{\link{method_selection}(estimator = "calibration")}.
#' @param B Number of bootstrap samples.
#' @param seed Seed of the random numbers. Results do not depend on \code{cores}.
#' @param cores Number of processor cores (one on Windows).
#' @param G Number of groups.
#' @return Object of class \code{"nmar_gof"} with \code{statistic}, \code{p.value}, the number
#'   \code{B} of bootstrap samples with a solution and their statistics \code{boot}.
#' @references
#' Archer, K. J., and Lemeshow, S. (2006). Goodness-of-fit test for a logistic regression model
#' fitted using survey sample data. The Stata Journal, 6(1), 97--105.
#' \doi{10.1177/1536867X0600600106}
#'
#' Hosmer, D. W., and Lemeshow, S. (1980). Goodness of fit tests for the multiple logistic
#' regression model. Communications in Statistics - Theory and Methods, 9(10), 1043--1069.
#' \doi{10.1080/03610928008827941}
#'
#' Pfeffermann, D., and Sikov, A. (2011). Imputation and estimation under nonignorable
#' nonresponse in household surveys with missing covariate information. Journal of Official
#' Statistics, 27(2), 181--209.
#' @seealso \code{\link{residuals.nmar_result_method}}
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(500), x2 = rnorm(500))
#' d$y <- 1 + d$x1 + d$x2 + rnorm(500)
#' d$y[runif(500) > plogis(1.5 - 0.5 * d$y)] <- NA
#' fit <- nmar(y ~ x1 + x2 | x2, d, method = method_exptilt())
#' nmar_gof(fit, B = 100, seed = 1)
#' @keywords tool
#' @export
nmar_gof <- function(object, B = 500L, seed = NULL, cores = 1L, G = 10L) {
  object <- .as_ps(object, "nmar_gof()", .tool_engines$outcome)
  .need_converged(object)
  d <- object$d
  discrete <- !is.null(d$fam) && d$fam$discrete
  clustered <- isTRUE(object$design$clustered)
  if (isTRUE(object$informative) || (discrete && clustered)) {
    w <- .gof_wald(object, G)
    out <- list(statistic = c(Wald = w[["statistic"]]),
                p.value = c(Wald = w[["p.value"]]), df = w[["df"]], B = 0L,
                boot = NULL, G = G)
    class(out) <- "nmar_gof"
    return(out)
  }
  stat <- if (discrete) function(x, db) .gof_discrete(x, db, G) else .gof_stats
  xi <- unname(object$xi)
  ctl <- object$control
  t0 <- stat(xi, d)
  one <- function(b) {
    db <- d
    db$y <- .rdraw(xi, d, d$X, d$V, "R")
    if (d$model == "respondents") {               # u depends on phi only
      f <- db$fam$fit(db$X, db$y)
      if (!f$conv) return(NULL)
      x <- xi
      x[.idx_theta(d)] <- f$phi
      return(tryCatch(stat(x, db), error = function(e) NULL))
    }
    fit <- tryCatch(.fit_core(db, ctl, xi), error = function(e) NULL)
    if (is.null(fit) || !fit$converged) return(NULL)
    tryCatch(stat(fit$xi, db), error = function(e) NULL)
  }
  tb <- .replicate_streams(B, one, seed, cores)
  tb <- do.call(rbind, tb[vapply(tb, is.numeric, TRUE)])
  nb <- NROW(tb)
  if (is.null(tb) || nb < 2L) stop("Fewer than two bootstrap replicates converged.")
  if (nb < 0.95 * B) {
    warning(B - nb, " of ", B, " bootstrap replicates failed and were dropped.",
            call. = FALSE)
  }
  pv <- vapply(names(t0), function(j) {
    up <- (1 + sum(tb[, j] >= t0[j])) / (nb + 1)
    if (!j %in% c("C3", "C4", "Dispersion")) return(up)
    min(1, 2 * min(up, (1 + sum(tb[, j] <= t0[j])) / (nb + 1)))
  }, numeric(1))
  out <- list(statistic = t0, p.value = pv, B = nb, boot = tb)
  if (discrete) {
    out$G <- G
    if (d$fam$name == "binomial" && d$model == "respondents") {
      s <- .split(xi, d)
      ng <- length(unique(.gof_groups(drop(d$X %*% s$beta), G)))
      out$chisq <- c(df = ng - 2,
                     p.value = stats::pchisq(t0[["HL"]], ng - 2, lower.tail = FALSE))
    }
  }
  class(out) <- "nmar_gof"
  out
}
