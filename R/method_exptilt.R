# Exponential tilting ------------------------------------------------------
#
# Assumptions:
#   response    P(R = 1 | y, z) = F(v'gamma_v + gamma_y y): it depends on the
#               outcome as modelled and on v only, not on the other covariates of
#               `outcome`, the instruments;
#   respondents y | z, R = 1 follows a GLM f_1(y | x). Nonrespondents then follow
#               f_0 prop. to f_1 (1 - p) / p, a tilted version of f_1;
#   data        the covariates of all nonrespondents are observed.
# Without instruments gamma_y is identified only through the form of f_1 and F. Such
# models are errors unless the user asks for them, see method_exptilt_model.R.
#
# The outcome model is fitted to the respondents. gamma then solves
#   score = "riddles":  the mean-score equations of Riddles, Kim and Im (2016)
#            (eq. 5, with the expectations under f_0 by quadrature): the score of
#            gamma for complete data, with that of a nonrespondent replaced by its
#            mean under f_0. Needs a correct f_1;
#   score = "morikawa": sum (1 - R / p) g*(z) = 0 with the efficient g* of Morikawa
#            and Kim (2021) (eq. 5.2), in closed form for a normal f_1 and a logit
#            link. The terms have mean zero for any function g*, so a wrong f_1
#            costs precision but not consistency. The equations may have no
#            solution near the true value; the estimates are then NA.
#
# Means are divided by the sum of the weights, also if the population size is given.
# For the outcome as modelled they use respondents' values and E_0(y | z) of
# nonrespondents ("riddles"), or R y / p + (1 - R / p) E*(y | z) ("morikawa"); for
# other variables, respondents weighted by w / p. Standard errors include the
# estimation of both models. For a finite population they use E_0 and f_0 also with
# "morikawa", so they need f_1 even where the estimates do not.
#
# With informative = TRUE the weights enter the equations of both models. For
# "riddles" it is needed if, given the covariates, the sampling probabilities
# depend on the outcome; "morikawa" is consistent without it.

.method_exptilt <- function() {
  list(label = "exponential tilting", needs = "outcome", fit = .fit_tilt,
       mean = .mean_tilt)
}

# score = "auto": "morikawa" where it exists, because its estimates do not depend on
# f_1. With skewed errors and n = 2000 the bias of "riddles" was -0.04 and 0.07 and
# its coverage 78% and 60%, against 97% and 93%. With normal errors they were equal.
#
# expectation = "fractional": see method_exptilt_fractional.R. `start`: gamma of the full
# sample, given for a bootstrap sample, which needs neither other starting values nor
# variances.
.fit_tilt <- function(x, control, score = c("auto", "morikawa", "riddles"),
                      informative = FALSE, expectation = c("quadrature", "fractional"),
                      exact = FALSE, identification = "instrument", start = NULL) {
  score <- match.arg(score)
  frac <- match.arg(expectation) == "fractional"
  if (frac) score <- "riddles"
  by_model <- identification == "model"           # method_exptilt_model.R
  o <- .tilt_design(x, control, isTRUE(informative) || frac, by_model)
  d <- o$d
  nr <- o$nr
  mk_ok <- d$fam$name == "gaussian" && identical(d$fam$glm$link, "identity") &&
    d$link$name == "logit"
  if (score == "auto") score <- if (by_model) "likelihood" else if (mk_ok) "morikawa" else
    "riddles"
  mk <- score == "morikawa"
  if (mk && (d$fam$name != "gaussian" || d$link$name != "logit")) {
    stop("score = \"morikawa\" is available for a normal outcome and a logit link ",
         "only.", call. = FALSE)
  }
  f <- d$fam$fit(d$X, d$y, d$m)
  xi <- c(f$phi, numeric(d$Q + 1L))
  out <- list(coefficients = stats::setNames(numeric(d$Q + 1L), x$u_names),
              converged = FALSE, instruments = o$instruments,
              options = list(score = score, informative = isTRUE(informative),
                             expectation = if (frac) "fractional" else "quadrature"),
              d = d, nr = nr)
  if (!f$conv) {
    warning(if (f$separation) "Separation in" else "No convergence of",
            " the outcome model.", call. = FALSE)
    return(out)
  }
  if (by_model) return(.fit_ml(out, x, xi, o$pos, control, start))
  solve <- function(st, once) {
    if (frac) {
      s <- .frac_solve(st, xi, d, control, isTRUE(exact), once)
      out$d <- s$d
      return(.tilt_choose(out, s$roots, xi, o$pos))
    }
    s <- if (!mk || !once) {
      .tilt_roots(if (mk) utils::head(st, 2L) else st, xi, d, control, .gamma_mip)
    }
    if (mk) {                                    # start from the "riddles" solution
      out$d$score <- d$score <- .mk_score
      if (NROW(s)) st <- rbind(s[1L, seq_len(ncol(st))], st)
      s <- .tilt_roots(st, xi, d, control, .gamma_mk)
    }
    .tilt_choose(out, s, xi, o$pos)
  }
  boot <- !is.null(start)
  if (length(start) == d$Q + 1L) o2 <- solve(rbind(start, deparse.level = 0), TRUE)
  out <- if (length(start) == d$Q + 1L && o2$converged) o2 else
    solve(.tilt_starts(xi, d, control), FALSE)
  if (!out$converged) return(out)
  if (frac) .frac_result(out, x, !boot) else .tilt_result(out, o$pos, x, !boot)
}

# Design object `d` of core_model.R for model = "respondents", method = "mip",
# and nonrespondents `nr`. `pos`: positions of the coefficients in the order of
# the response formula among gamma = (gamma_v, gamma_y).
.tilt_design <- function(x, control, informative, by_model = FALSE) {
  R <- x$R
  if (!is.null(x$C)) stop("`calib` is not used by method = \"exptilt\".", call. = FALSE)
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
    stop("method = \"exptilt\" needs the covariates of all nonrespondents; missing ",
         "values in ", paste(unique(colnames(Z)[colSums(is.na(Z)) > 0]),
                             collapse = ", "), ".", call. = FALSE)
  }
  if (anyNA(x$w)) stop("method = \"exptilt\" needs the weights of all ",
                       "nonrespondents.", call. = FALSE)
  inst <- setdiff(colnames(x$X), .aliased(Z[R, ]))
  if (!length(inst) && !by_model) {
    stop("The outcome model has no covariate outside the response model: the ",
         "effect of the outcome on response is identified only through the ",
         "functional form.", call. = FALSE)
  }
  fam <- .resp_family(x$family, control$n_gh)
  fam$check(x$y)
  d <- list(X = x$X[R, , drop = FALSE], V = x$V[R, , drop = FALSE], y = x$y,
            w = x$w[R], rows = which(R), P = ncol(x$X), D = fam$D, Q = ncol(x$V),
            N = sum(x$w), method = "mip", model = "respondents", link = x$link,
            fam = fam, g = identity, el = FALSE, own = "(Intercept)",
            X0 = x$X[!R, , drop = FALSE], V0 = x$V[!R, , drop = FALSE])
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
# models and a free intercept on the logit scale. The intercept makes it independent
# of the shape of the errors: if y = mu(z) + e among respondents with a logit link,
#   logit P(R = 1 | z) = v'gamma_v + gamma_y mu(z) - log E exp(-gamma_y e),
# and only the last term, a constant, needs the distribution of e. NA if E(1 / p) is
# infinite under the models for some z: then f_0 does not exist and there is no
# solution, whatever the quadrature gives.
.tilt_loglik <- function(xi, d) {
  r <- .tilt_resp(d)
  l <- if (!is.null(d$score$lodds)) -d$score$lodds(xi, d) else
    -c(.kernel(xi, d)$lodds, .kernel_Rc(xi, d)$lodds)
  if (!all(is.finite(l))) return(NA_real_)
  a <- stats::uniroot(function(a) sum(r$m * (r$R - stats::plogis(a + l))),
                      c(-40 - max(l), 40 - min(l)), tol = 1e-8)$root
  sum(r$m * stats::plogis((2 * r$R - 1) * (a + l), log.p = TRUE))
}

# Distinct solutions from all starting values: a matrix with columns gamma,
# log-likelihood and iterations, the largest likelihood first. The terms of the
# equations can vanish as |gamma_y| grows, and a solver then stops where they are
# small although there is no solution nearby. There the next Newton step is about 1
# on the scale of the linear predictor, while at a solution it is about 0.
.tilt_roots <- function(starts, xi, d, control, solve) {
  d$memo <- new.env(parent = emptyenv())
  ig <- .idx_gamma(d)
  q <- length(ig)
  out <- matrix(0, 0L, q + 2L)
  for (i in seq_len(nrow(starts))) {
    s <- tryCatch(solve(.with_gamma(xi, d, starts[i, ]), d, control),
                  error = function(e) list(conv = FALSE))
    if (!s$conv) next
    g <- s$xi[ig]
    u <- .q_mip(s$xi, d)
    step <- .solve_eq(.jac_mip(s$xi, d, TRUE), colSums(u$R) + colSums(u$Rc))
    if (is.null(step) || any(abs(step) > 1e-4 * pmax(abs(g), d$typ))) next
    ll <- .tilt_loglik(s$xi, d)
    if (!is.finite(ll)) next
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

# ---- Efficient score of Morikawa and Kim ---------------------------------
#
# f_1 = N(mu, s2) and O = (1 - p) / p = exp(-l - g y) with l = v'gamma_v and
# g = gamma_y. E_1 is the mean under f_1 and E*(a) = E_1(a O / p) / E_1(O / p).
#   k   = E_1(O) / E_1(O / p) = plogis(t),  t = l + g mu - 1.5 g^2 s2
#   g*  = E*(p u) = k (v, h),  h = mu - g s2 = E_0(y | z),  u = (v, y)
#   Ey  = E*(y) = h - g s2 (1 - k)

# These terms and the derivatives of t, h and Ey with respect to the linear
# predictor of mu, log(sigma) and gamma_y (columns). For gamma_v they are
# v, 0 and g s2 k (1 - k) v.
.mk_terms <- function(xi, d, X, V) {
  s <- .split(xi, d)
  lin <- drop(X %*% s$beta)
  mu <- d$fam$linkinv(lin)
  me <- d$fam$mueta(lin)
  g <- s$gy
  s2 <- s$sigma^2
  t <- .vg(s, d, X, V) + g * mu - 1.5 * g^2 * s2
  k <- stats::plogis(t)
  k0 <- stats::plogis(-t)
  h <- mu - g * s2
  dt <- cbind(g * me, -3 * g^2 * s2, mu - 3 * g * s2)
  dh <- cbind(me, -2 * g * s2, -s2)
  dE <- dh - outer(k0, c(0, 2 * g * s2, s2)) + g * s2 * k * k0 * dt
  list(k = k, logk = stats::plogis(t, log.p = TRUE), k0 = k0, h = h,
       Ey = h - g * s2 * k0, dt = dt, dh = dh, dE = dE, dEv = g * s2 * k * k0)
}

# (1 - R / p) k, times the weights: the factors of (v, h) in the contributions.
.mk_ck <- function(k, xi, d) {
  list(R = -exp(k$R$logk - .eta_obs(xi, d)) * .mw(d),
       Rc = k$Rc$k * (if (is.null(d$m0)) 1 else d$m0))
}

.mk_both <- function(xi, d) {
  list(R = .mk_terms(xi, d, d$X, d$V), Rc = .mk_terms(xi, d, d$X0, d$V0))
}

.q_mk <- function(xi, d, k = .mk_both(xi, d)) {
  c0 <- .mk_ck(k, xi, d)
  list(R = cbind(d$V, k$R$h) * c0$R, Rc = cbind(d$V0, k$Rc$h) * c0$Rc)
}

.jac_mk <- function(xi, d, gamma_only = FALSE, k = .mk_both(xi, d)) {
  c0 <- .mk_ck(k, xi, d)
  one <- function(X, V, k, ck) {
    G <- cbind(V, k$h)
    A <- G * (ck * k$k0)
    f <- colSums(ck * k$dh)
    Jg <- cbind(crossprod(A, V), crossprod(A, k$dt[, 3L]))
    q <- ncol(G)
    Jg[q, q] <- Jg[q, q] + f[3L]
    if (gamma_only) return(Jg)
    Jt <- cbind(crossprod(A, X * k$dt[, 1L]), crossprod(A, k$dt[, 2L]))
    p <- ncol(X)
    Jt[q, ] <- Jt[q, ] + c(crossprod(X, ck * k$dh[, 1L]), f[2L])
    cbind(Jt, Jg)
  }
  J <- one(d$X, d$V, k$R, c0$R) + one(d$X0, d$V0, k$Rc, c0$Rc)
  ig <- if (gamma_only) seq_len(d$Q + 1L) else .idx_gamma(d)
  J[, ig] <- J[, ig] - crossprod(cbind(d$V, k$R$h) * c0$R, cbind(d$V, d$y))
  unname(J)
}

.mk_score <- list(name = "morikawa", q = .q_mk, jac = .jac_mk)
.is_mk <- function(d) identical(d$score$name, "morikawa")

# g* is of the order exp(-1.5 g^2 s2): all terms of the equations vanish as
# |gamma_y| grows, and a solver of the equations as they are can run away to
# infinity from any starting value. The solver uses them divided by sum k, which has
# the same solutions and does not vanish.
.mk_equations <- function(xi, d) {
  m0 <- if (is.null(d$m0)) 1 else d$m0
  last <- NULL                                   # f and its Jacobian are needed at the same g
  ev <- function(g, jac) {
    if (!identical(last$g, g)) {
      x <- .with_gamma(xi, d, g)
      k <- .mk_both(x, d)
      q <- .q_mk(x, d, k)
      K <- sum(k$R$k * .mw(d)) + sum(k$Rc$k * m0)
      last <<- list(g = g, x = x, k = k, K = K, f = (colSums(q$R) + colSums(q$Rc)) / K)
    }
    f <- last$f
    if (!jac) return(unname(f))
    x <- last$x
    k <- last$k
    K <- last$K
    kR <- k$R$k * k$R$k0 * .mw(d)
    kRc <- k$Rc$k * k$Rc$k0 * m0
    dK <- c(crossprod(d$V, kR) + crossprod(d$V0, kRc),
            sum(kR * k$R$dt[, 3L]) + sum(kRc * k$Rc$dt[, 3L]))
    unname((.jac_mk(x, d, TRUE, k) - outer(f, dK)) / K)
  }
  list(fn = function(g) ev(g, FALSE), jac = function(g) ev(g, TRUE))
}

.gamma_mk <- function(xi, d, ctl) {
  eq <- .mk_equations(xi, d)
  sol <- .newton(eq$fn, eq$jac, xi[.idx_gamma(d)],
                 scale = colMeans(abs(cbind(d$V, d$y))) + 1e-300, tol = ctl$tol,
                 maxit = ctl$maxit)
  list(xi = .with_gamma(xi, d, sol$par), conv = sol$conv, iter = sol$iter)
}

# Row of the efficient estimator of the mean of the outcome for .row_var(), in the
# notation of core_variance.R: e = R y / p + (1 - R / p) Ey.
.row_mk <- function(xi, d, nr) {
  k <- .mk_both(xi, d)
  w <- d$w
  O <- exp(-.eta_obs(xi, d))
  r <- d$y - k$R$Ey
  AR <- w * (d$y + O * r)
  ARc <- nr$w * k$Rc$Ey
  one <- function(X, V, k, a) c(crossprod(X, a * k$dE[, 1L]), sum(a * k$dE[, 2L]),
                                crossprod(V, a * k$dEv), sum(a * k$dE[, 3L]))
  D <- one(d$X, d$V, k$R, -w * O) + one(d$X0, d$V0, k$Rc, nr$w)
  ig <- .idx_gamma(d)
  D[ig] <- D[ig] - crossprod(cbind(d$V, d$y), w * O * r)
  s2 <- .split(xi, d)$sigma^2
  list(AR = AR, ARc = ARc, GR = d$y, G0 = k$Rc$h, D = D, Dl = AR - w * k$R$Ey,
       Fu = function(c) sum((2 * AR - w * (c + d$y)) * (d$y - c)) +
         sum(nr$w * ((2 * k$Rc$Ey - c - k$Rc$h) * (k$Rc$h - c) - s2)),
       imp = 0, est = (sum(AR) + sum(ARc)) / d$N)
}

# ---- Variances and means -------------------------------------------------

.tilt_names <- function(d, x) {
  c(colnames(d$X), d$fam$dnames, paste0("resp:", c(colnames(d$V), x$y_name)))
}

# `se = FALSE`: the mean and the weights only.
.tilt_result <- function(out, pos, x, se = TRUE) {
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
  names(out$xi) <- .tilt_names(d, x)
  nr <- out$nr
  mk <- .is_mk(d)
  if (!se) {
    out$mean_y <- if (mk) .row_mk(xi, d, nr)$est else
      (sum(d$w * d$y) + sum(nr$w * .mom_Rc(xi, d, nr$X, nr$V)$m0)) / d$N
    return(out)
  }
  if (mk) {
    r <- .row_mk(xi, d, nr)
    P <- .sand_parts(xi, d, nr, x$des)
    out$mean_y <- r$est
    if (!is.null(P)) out$var_y <- .row_var(P, r, d, nr, x$des) / d$N^2
  } else {
    m0 <- .mom_Rc(xi, d, nr$X, nr$V)$m0
    sw <- .sandwich(xi, d, nr, x$des, "mean")
    P <- sw$parts
    out$mean_y <- (sum(d$w * d$y) + sum(nr$w * m0)) / d$N
    out$var_y <- sw$var[["Y2"]]
  }
  if (is.null(P)) {
    warning("Singular Jacobian: the response model is not, or only weakly, ",
            "identified. Standard errors are NA.", call. = FALSE)
    return(out)
  }
  ig <- .idx_gamma(d)
  out$vcov <- (P$Ai %*% P$B %*% t(P$Ai))[ig, ig][pos, pos]
  out$parts <- P
  if (!mk && is.null(d$m)) {                     # "morikawa" does not need it
    out$informative_test <- .informative_test(xi, d, nr, P, x$des)
    p <- out$informative_test[["p.value"]]
    if (isTRUE(p < 0.01)) {
      warning("The sampling weights are related to the outcome given the ",
              "covariates (p = ", format.pval(p, 2), "): the mean of the outcome ",
              "is then biased. Consider informative = TRUE.", call. = FALSE)
    }
  }
  out
}

# With e = z - mean, the row of the core for the total of e / p is used. With a
# finite population (u = 1) its covariance with the equations for gamma contains
# e of the nonrespondents, sum_{R^c} q_i e_i. This is estimated by
# sum_R (1 - p_i) / p_i q_i0 e_i, q_i0 the term of i as a nonrespondent.
.mean_tilt <- function(fit, Z) {
  d <- fit$d
  nr <- fit$nr
  xi <- unname(fit$xi)
  a <- fit$weights
  des <- fit$input$des
  P <- fit$parts
  est <- colSums(a * Z) / sum(a)
  se <- rep(NA_real_, length(est))
  is_y <- colnames(Z) == fit$input$y_name
  est[is_y] <- fit$mean_y
  if (is.null(P)) return(list(est = est, se = se))
  se[is_y] <- sqrt(max(fit$var_y, 0))
  d1 <- d
  d1[c("X0", "V0")] <- d[c("X", "V")]
  d1$m0 <- d$m
  q0 <- .q_mip(xi, d1)$Rc * (a / d$w - 1)
  for (j in which(!is_y)) {
    e <- Z[, j] - est[j]
    d$g <- function(y) e
    r <- .row_Y1(xi, d, nr, a, rep(0, nr$n))
    v <- .row_var(P, r, d, nr, des)
    if (is.null(des)) {
      v <- v + 2 * .u(d) * sum(drop(r$D %*% P$Ai)[P$ig] * colSums(q0 * e))
    }
    se[j] <- sqrt(max(v, 0)) / sum(a)
  }
  list(est = est, se = se)
}
