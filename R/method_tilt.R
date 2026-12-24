# Exponential tilting ------------------------------------------------------
#
# Assumptions:
#   response    P(R = 1 | y, z) = F(v'gamma_v + gamma_y y): it depends on the
#               outcome as modelled and on v only, not on the other covariates of
#               `outcome`, the instruments;
#   respondents y | z, R = 1 follows a GLM f_1(y | x). Nonrespondents then follow
#               f_0 prop. to f_1 (1 - p) / p, a tilted version of f_1;
#   data        the covariates of all nonrespondents are observed.
# Without instruments gamma_y is identified only through the form of f_1 and F;
# such models are errors.
#
# The outcome model is fitted to the respondents. gamma then solves the
# mean-score equations of Riddles, Kim and Im (2016) (eq. 5, with the
# expectations under f_0 by quadrature): the score of gamma for complete data,
# with that of a nonrespondent replaced by its mean under f_0. They need a correct
# f_1.
#
# Means: for the outcome as modelled, observed values of respondents and
# E_0(y | z) of nonrespondents; for other variables, respondents weighted by w / p.
# Standard errors include the estimation of both models.
#
# With informative = TRUE the weights enter the equations of both models. It is
# needed if, given the covariates, the sampling probabilities depend on the
# outcome.

.method_tilt <- function() {
  list(label = "exponential tilting", needs = "outcome", fit = .fit_tilt,
       mean = .mean_tilt)
}

.fit_tilt <- function(x, control, informative = FALSE) {
  o <- .tilt_design(x, control, isTRUE(informative))
  d <- o$d
  nr <- o$nr
  f <- d$fam$fit(d$X, d$y, d$m)
  xi <- c(f$phi, numeric(d$Q + 1L))
  out <- list(coefficients = stats::setNames(numeric(d$Q + 1L), x$u_names),
              converged = FALSE, instruments = o$instruments,
              options = list(informative = isTRUE(informative)), d = d, nr = nr)
  if (!f$conv) {
    warning(if (f$separation) "Separation in" else "No convergence of",
            " the outcome model.", call. = FALSE)
    return(out)
  }
  s <- .tilt_roots(.tilt_starts(xi, d, control), xi, d, control, .gamma_mip)
  out <- .tilt_choose(out, s, xi, o$pos)
  if (out$converged) .tilt_result(out, o$pos, x) else out
}

# Design object `d` of core_model.R for model = "respondents", method = "mip",
# and nonrespondents `nr`. `pos`: positions of the coefficients in the order of
# the response formula among gamma = (gamma_v, gamma_y).
.tilt_design <- function(x, control, informative) {
  R <- x$R
  if (!is.null(x$C)) stop("`calib` is not used by method = \"tilt\".", call. = FALSE)
  if (all(R)) stop("There are no nonrespondents in the data.", call. = FALSE)
  if (!is.numeric(x$y)) stop("The outcome must be numeric, 0/1 if it is binary.",
                             call. = FALSE)
  new <- setdiff(colnames(x$V), x$u_names)
  if (length(new)) {
    stop(paste(new, collapse = ", "), ": categories without respondents must be ",
         "merged.", call. = FALSE)
  }
  Z <- cbind(x$V, x$X)
  if (anyNA(Z)) {
    stop("method = \"tilt\" needs the covariates of all nonrespondents; missing ",
         "values in ", paste(unique(colnames(Z)[colSums(is.na(Z)) > 0]),
                             collapse = ", "), ".", call. = FALSE)
  }
  if (anyNA(x$w)) stop("method = \"tilt\" needs the weights of all ",
                       "nonrespondents.", call. = FALSE)
  inst <- setdiff(colnames(x$X), .aliased(Z[R, ]))
  if (!length(inst)) {
    stop("The outcome model has no covariate outside the response model: the ",
         "effect of the outcome on response is identified only through the ",
         "functional form.", call. = FALSE)
  }
  fam <- .resp_family(x$family, control$n_gh)
  fam$check(x$y)
  d <- list(X = x$X[R, , drop = FALSE], V = x$V[R, , drop = FALSE], y = x$y,
            w = x$w[R], rows = which(R), P = ncol(x$X), D = fam$D, Q = ncol(x$V),
            N = x$N, method = "mip", model = "respondents", link = x$link,
            fam = fam, g = identity, el = FALSE, own = if (length(x$own)) x$own,
            TV = x$TV, X0 = x$X[!R, , drop = FALSE], V0 = x$V[!R, , drop = FALSE])
  if (length(d$y) <= d$P + d$D + d$Q) {
    stop("Too few respondents for the model.", call. = FALSE)
  }
  if (stats::sd(d$y) == 0) stop("The outcome is constant among respondents.",
                                call. = FALSE)
  if (x$variance == "superpopulation") d$u <- 0
  if (informative) {
    d$m <- d$w
    d$m0 <- x$w[!R]
  }
  d$typ <- 1 / pmax(sqrt(colMeans(cbind(d$V, d$y)^2)), 1e-300)
  nr <- list(n = sum(!R), rows = which(!R), X = d$X0, V = d$V0, w = x$w[!R],
             cov_obs = TRUE, w_obs = TRUE)
  yn <- setdiff(x$u_names, colnames(x$V))
  list(d = d, nr = nr, instruments = inst,
       pos = match(x$u_names, c(colnames(x$V), yn)))
}

# ---- Solutions of the equations ------------------------------------------

# Response indicators and weights of all units, respondents first.
.tilt_resp <- function(d) {
  n1 <- length(d$y)
  n0 <- nrow(d$X0)
  m <- if (is.null(d$m)) rep(1, n1 + n0) else c(d$m, d$m0)
  list(R = rep(c(1, 0), c(n1, n0)), m = m / mean(m))
}

# Starting values of gamma (rows). First the binary regression of R on v and the
# fitted outcome: with a logit link and a normal outcome this is the maximum
# likelihood estimate for the response probability given z, since
#   logit P(R = 1 | z) = v'gamma_v + gamma_y mu - gamma_y^2 sigma^2 / 2.
# Then response at random, and effects of y of both signs.
.tilt_starts <- function(xi, d, control) {
  r <- .tilt_resp(d)
  s <- .split(xi, d)
  mu <- d$fam$linkinv(drop(rbind(d$X, d$X0) %*% s$beta))
  p0 <- min(max(stats::weighted.mean(r$R, r$m), 0.01), 0.99)
  g <- tryCatch(suppressWarnings(stats::glm.fit(
    cbind(rbind(d$V, d$V0), mu), r$R, weights = r$m,
    family = stats::binomial(d$link$name)))$coefficients, error = function(e) NULL)
  q <- d$Q + 1L
  if (!is.null(g)) {
    g <- unname(ifelse(is.na(g), 0, g))
    if (d$link$name == "logit" && d$fam$name == "gaussian") {
      g[1L] <- g[1L] + g[q]^2 * s$sigma^2 / 2
    }
  }
  gy <- c(0, if (control$multistart) c(-0.5, 0.5, -1, 1, -2, 2) / stats::sd(d$y))
  rbind(g, cbind(d$link$linkfun(p0) - gy * mean(d$y),
                 matrix(0, length(gy), d$Q - 1L), gy), deparse.level = 0)
}

# Log-likelihood of the response indicators given z, with P(R = 1 | z) from the two
# models. NA if E(1 / p) is infinite under them for some z: then f_0 does not exist
# and there is no solution, whatever the quadrature gives.
.tilt_loglik <- function(xi, d) {
  m <- .tilt_resp(d)$m
  l <- c(-.kernel(xi, d)$lodds, .kernel(xi, d, d$X0, d$V0)$lodds)
  sum(m * stats::plogis(l, log.p = TRUE))
}

# Distinct solutions from all starting values: a matrix with columns gamma,
# log-likelihood and iterations, the largest likelihood first. The equations are
# sums of terms that vanish as |gamma_y| grows, so a solver with an absolute
# criterion also stops far from any solution. Here a sum must be small relative to
# the sum of the absolute values of its terms.
.tilt_roots <- function(starts, xi, d, control, solve) {
  ig <- .idx_gamma(d)
  q <- length(ig)
  out <- matrix(0, 0L, q + 2L)
  for (i in seq_len(nrow(starts))) {
    s <- tryCatch(solve(.with_gamma(xi, d, starts[i, ]), d, control),
                  error = function(e) list(conv = FALSE))
    if (!s$conv) next
    u <- .q_mip(s$xi, d)
    if (!isTRUE(all(abs(colSums(u$R) + colSums(u$Rc)) <=
                      1e-6 * (colSums(abs(u$R)) + colSums(abs(u$Rc)))))) next
    ll <- .tilt_loglik(s$xi, d)
    if (!is.finite(ll)) next
    g <- s$xi[ig]
    same <- apply(out, 1L, function(o)
      max(abs(o[seq_len(q)] - g) / pmax(abs(g), d$typ)) < 1e-5)
    if (!any(same)) out <- rbind(out, c(g, ll, s$iter))
  }
  out[order(-out[, q + 1L]), , drop = FALSE]
}

# Choice of the solution. All solutions have mean-zero equations, but only one is
# near the true value, where P(R = 1 | z) also fits the response indicators best.
# The solution with the largest likelihood is used, unless a likelihood ratio
# comparison with a constant response rate rejects it at the level 0.001: the
# constant rate is a special case of the model. Solutions rejected in this way are
# in `roots`, but only others that are not rejected cause a warning.
.tilt_choose <- function(out, s, xi, pos) {
  if (!nrow(s)) return(out)
  d <- out$d
  q <- d$Q + 1L
  r <- .tilt_resp(d)
  p0 <- stats::weighted.mean(r$R, r$m)
  l0 <- sum(r$m) * (p0 * log(p0) + (1 - p0) * log(1 - p0))
  ok <- sum(2 * (l0 - s[, q + 1L]) <= stats::qchisq(0.999, q))
  roots <- s[, c(pos, q + 1L), drop = FALSE]
  colnames(roots) <- c(names(out$coefficients), "loglik")
  if (nrow(s) > 1L || ok == 0L) out$roots <- roots
  if (ok == 0L) {
    warning("With the ", if (nrow(s) > 1L) "solutions" else "only solution",
            " found, the models explain who responded worse than a constant ",
            "response rate does (log-likelihood ", signif(s[1L, q + 1L], 5),
            " against ", signif(l0, 5), "), so it is not used; see `roots`.",
            call. = FALSE)
    return(out)
  }
  if (ok > 1L) {
    warning("The equations have ", ok, " solutions; see `roots`. The one with ",
            "the largest likelihood of the response indicators is used.",
            call. = FALSE)
  }
  out$converged <- TRUE
  out$iterations <- s[1L, q + 2L]
  out$xi <- .with_gamma(xi, d, s[1L, seq_len(q)])
  out$coefficients[] <- s[1L, pos]
  out
}

# ---- Variances and means -------------------------------------------------

.tilt_result <- function(out, pos, x) {
  d <- out$d
  xi <- out$xi
  mu <- d$fam$linkinv(drop(d$X %*% .split(xi, d)$beta))
  s <- .split(xi, d)
  if (!all(d$fam$finite_ip(mu, s$disp, s$gy, d$link$name, 2))) {
    warning("E(1 / p^2) is infinite for some covariate values under the fitted ",
            "models: means of variables other than the modelled outcome have no ",
            "finite variance.", call. = FALSE)
  }
  out$weights <- .a_obs(xi, d)
  names(out$xi) <- c(colnames(d$X), d$fam$dnames, paste0("resp:", colnames(d$V)),
                     paste0("resp:", x$y_name))
  sw <- .sandwich(xi, d, out$nr, x$des, "mean")
  if (is.null(sw)) {
    warning("Singular Jacobian: the response model is not, or only weakly, ",
            "identified. Standard errors are NA.", call. = FALSE)
    return(out)
  }
  ig <- .idx_gamma(d)
  out$vcov <- sw$vcov[ig, ig][pos, pos]
  out$parts <- sw$parts
  out$var_y <- sw$var[["Y2"]]
  if (is.null(d$m)) {
    out$informative_test <- .informative_test(xi, d, out$nr, sw$parts, x$des)
    p <- out$informative_test[["p.value"]]
    if (isTRUE(p < 0.01)) {
      warning("The sampling weights are related to the outcome given the ",
              "covariates (p = ", format.pval(p, 2), "). Consider informative = ",
              "TRUE.", call. = FALSE)
    }
  }
  out
}

.mean_tilt <- function(fit, Z) {
  d <- fit$d
  nr <- fit$nr
  xi <- unname(fit$xi)
  a <- fit$weights
  est <- colSums(a * Z) / sum(a)
  se <- rep(NA_real_, length(est))
  P <- fit$parts
  is_y <- colnames(Z) == fit$input$y_name
  if (any(is_y)) {
    est[is_y] <- (sum(d$w * d$y) + sum(nr$w * .mom_Rc(xi, d, nr$X, nr$V)$m0)) / d$N
    if (!is.null(P)) se[is_y] <- sqrt(max(fit$var_y, 0))
  }
  if (is.null(P)) return(list(est = est, se = se))
  for (j in which(!is_y)) {
    e <- Z[, j] - est[j]
    d$g <- function(y) e
    r <- .row_Y1(xi, d, nr, a, rep(0, nr$n))
    se[j] <- sqrt(max(.row_var(P, r, d, nr, fit$input$des), 0)) / sum(a)
  }
  list(est = est, se = se)
}
