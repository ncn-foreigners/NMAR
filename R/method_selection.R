# Selection models ---------------------------------------------------------
#
# An outcome model f(y | x) for the FULL SAMPLE and a response model
# P(R = 1 | y, v) = F(v'gamma_v + gamma_y y), e.g.
#   nmar_fit(responded ~ v + y, data, outcome = y ~ v + x, calib = ~ v + x,
#            method = "selection")
#
# estimator = "calibration" (Pfeffermann and Sikov, 2011): the outcome model is
#   fitted by the respondents' likelihood given gamma, gamma by reproducing the
#   totals of v and of the index x'beta. `calib` must contain all covariates of the
#   response model and at least one covariate of `outcome` outside it, the
#   instrument. The covariates of nonrespondents are needed only if their totals
#   are taken from the sample. Solved by the core.
#   Assumptions: the response model, and that the instruments do not affect
#   response given y and v. The outcome model matters only for means with the
#   imputation term (see .mean_selection).
#
# estimator = "likelihood": maximum of the full likelihood
#     sum_R log{f(y | x) p(y, v)} + sum_Rc log{1 - pi(z)},
#   pi(z) = E{p(Y, v) | x} under f. Needs the covariates of all nonrespondents;
#   `totals` are not used, means are relative to the sum of the weights. The highest
#   of the maxima found from several starts is used. Assumptions: both models,
#   including the distribution of the outcome.
#
# estimator = "heckman" (normal outcome, probit link): the selection model of
#   Heckman (1979), y = x'beta + sigma e, R = 1 if v'g + u > 0, (e, u) standard
#   normal with correlation rho. Same assumptions as "likelihood", for another
#   response model, see below.
#
# Two response models. In Heckman's model, with a = 1 / sqrt(1 - rho^2),
#     P(R = 1 | y, z) = pnorm{a v'g + (a rho / sigma) (y - x'beta)},
# so that response depends on y through its residual, not on y itself. With
# gamma_v = a g and gamma_y = a rho / sigma, i.e. a = sqrt(1 + gamma_y^2 sigma^2)
# and rho = gamma_y sigma / a, the models are
#     "heckman":                  pnorm{v'gamma_v + gamma_y (y - x'beta)},
#     "likelihood" with probit:   pnorm(v'gamma_v + gamma_y y).
# If x'beta is in the span of v (all outcome covariates are in the response
# model), these are one model with different coefficients of v. Otherwise they
# differ in the covariates x* of the outcome model outside v. "likelihood" is a
# Heckman model with selection covariates (v, x) in which the coefficients of x* are
# not free but rho beta* / sigma: x* affects response, through y only, and is an
# instrument. "heckman" says that x* does not affect response unless y is known;
# given y its coefficients are -gamma_y beta*. There x* does not help to identify
# rho; this needs a covariate of the response model outside the outcome model.
# With "heckman" the outcome in `formula` stands for its residual.
#
# Computation: "heckman" is the first model with v replaced by (v, x) and the
# coefficients -gamma_y beta of x, so all functions of the core apply, and the
# chain rule gives derivatives for the free parameters.

.method_selection <- function() {
  list(label = "selection model", needs = "outcome", fit = .fit_selection,
       mean = .mean_selection)
}

# informative: weight the scores (pseudo-likelihood), needed if sampling depends on
#              y given the covariates. Default: only for the likelihood estimators
# imputation:  mean of the modelled outcome with the imputation term instead of the
#              mean weighted by w / p. It relies on
#              the distribution of the outcome: with exponential instead of normal
#              errors (sd 1, logit, n = 2000) its bias was -0.07 for "calibration"
#              and -0.08 for "likelihood", that of the weighted mean 0 and -0.02.
#              Default for "heckman": there the weights w / p have heavy tails, and in
#              data from the model the weighted mean had standard errors 23% too small
.fit_selection <- function(x, control,
                           estimator = c("calibration", "likelihood", "heckman"),
                           informative = estimator != "calibration",
                           imputation = estimator == "heckman") {
  estimator <- match.arg(estimator)
  f <- if (estimator == "calibration") .sel_calibration(x, control, informative) else
    .sel_likelihood(x, control, informative, estimator == "heckman")
  f$estimator <- estimator
  if (f$converged) {
    # p then contains the difference and the imputed values are wrong
    W <- .N_hat(f$d, f$nr)
    if (imputation && abs(W / f$d$N - 1) > 0.1) {
      warning("The weights of the sample add up to ", signif(W, 7), ", N is ",
              format(f$d$N, scientific = FALSE), ": the mean of the outcome is ",
              "computed with weights w / p, without the imputation term.",
              call. = FALSE)
      imputation <- FALSE
    }
    k <- if (!imputation) "Y1" else if (!is.na(f$estimates[["Y2"]])) "Y2" else
      if (!is.na(f$estimates[["Y3"]])) "Y3" else "Y1"
    f$y_mean <- c(Y1 = "Y1: mean weighted by w / p",
                  Y2 = "Y2: imputation given the nonrespondents' covariates",
                  Y3 = "Y3: imputation, covariates of nonrespondents estimated")[[k]]
  }
  f
}

# Design object `d` of core_model.R and nonrespondents `nr`, as in ps_nmar().
.sel_design <- function(x, control, informative) {
  R <- x$R
  if (is.factor(x$y) || is.character(x$y)) {
    stop("The outcome must be numeric.", call. = FALSE)
  }
  y <- as.numeric(x$y)
  lost <- setdiff(colnames(x$V), x$u_names)
  if (length(lost)) {
    stop("Categories of the response model without respondents must be merged: ",
         paste(lost, collapse = ", "), ".", call. = FALSE)
  }
  fam <- .resp_family(x$family, control$n_gh)
  gauss <- fam$name == "gaussian" && inherits(fam$glm, "family") &&
    fam$glm$link == "identity"
  d <- list(X = x$X[R, , drop = FALSE], V = x$V[R, , drop = FALSE], y = y,
            w = x$w[R], rows = which(R), P = ncol(x$X), Q = ncol(x$V), D = fam$D,
            N = x$N,
            model = "sample", link = x$link, gh = .gh_normal(control$n_gh),
            gl = .gl_rule(control$n_gl), g = identity, el = FALSE,
            own = if (length(x$own)) x$own, TV = x$TV, dnames = fam$dnames)
  if (informative) d$m <- d$w
  if (x$variance == "superpopulation") d$u <- 0
  if (is.null(x$des)) {
    d$Bbb <- if (anyNA(x$w) || all(R)) NA_real_ else sum(.bfac(x$w, d))
  }
  fam$check(y)
  if (!gauss) d$fam <- fam                       # NULL: the core's Gaussian code
  if (length(y) <= d$P + d$D + d$Q) {
    stop("Too few respondents for the models.", call. = FALSE)
  }
  sy <- stats::sd(y)
  if (!is.finite(sy) || sy == 0) {
    stop("The outcome is constant among respondents.", call. = FALSE)
  }
  ty <- function(M) 1 / pmax(sqrt(colMeans(M^2)), 1e-300)
  d$typ <- c(ty(d$X) * if (gauss) sy else 1, rep(1, d$D), ty(d$V),
             1 / sqrt(mean(y^2)))
  nr <- list(n = sum(!R), rows = which(!R), X = x$X[!R, , drop = FALSE],
             V = x$V[!R, , drop = FALSE], w = x$w[!R])
  nr$cov_obs <- nr$n > 0L && !anyNA(nr$X) && !anyNA(nr$V)
  nr$w_obs <- nr$n > 0L && !anyNA(nr$w)
  list(d = d, nr = nr)
}

# Positions of the response coefficients (gamma_v, gamma_y) in the order of the
# formula: the outcome is the only column of U that is not in V.
.sel_order <- function(x) {
  match(x$u_names, c(colnames(x$V), setdiff(x$u_names, colnames(x$V))))
}

.sel_calibration <- function(x, control, informative) {
  if (is.null(x$C)) {
    stop("estimator = \"calibration\" needs `calib`.", call. = FALSE)
  }
  o <- .sel_design(x, control, informative)
  d <- o$d
  nr <- o$nr
  d$method <- "calibration"
  vn <- colnames(d$V)
  miss <- setdiff(vn, names(x$tot))
  if (length(miss)) {
    stop("`calib` must contain all covariates of the response model; missing: ",
         paste(miss, collapse = ", "), ".", call. = FALSE)
  }
  xt <- setdiff(intersect(colnames(d$X), names(x$tot)), "(Intercept)")
  Z <- cbind(d$V, d$X[, xt, drop = FALSE])
  if (ncol(Z) - length(.aliased(Z)) <= d$Q) {
    cand <- setdiff(colnames(d$X), vn)
    stop("not identified: `calib` must contain a covariate of `outcome` that is ",
         "not in the response model", if (length(cand))
           paste0(" (", paste(cand, collapse = ", "), ")"), ".", call. = FALSE)
  }
  unused <- setdiff(names(x$tot), c(vn, xt))
  if (length(unused)) {
    warning("Calibration variables outside both models are not used: ",
            paste(unused, collapse = ", "), ".", call. = FALSE)
  }
  d$Vtot <- unname(x$tot[vn])
  d$xt_idx <- match(xt, colnames(d$X))
  d$Xt_tot <- unname(x$tot[xt])
  d$xt_names <- xt
  .check_totals(Z, c(d$Vtot, d$Xt_tot), d$N)
  if (length(d$own) && nr$n && !is.null(x$des) &&
      is.null(.cal_own0(numeric(d$P + d$D + d$Q + 1L), d, nr))) .need_own0(NULL, nr)

  if (is.null(d$fam)) {
    ols <- stats::lm.fit(d$X, d$y)
    th <- c(ols$coefficients, log(sum(ols$residuals^2) / (length(d$y) - d$P)) / 2)
  } else {
    f0 <- d$fam$fit(d$X, d$y, d$m)
    if (f0$separation) stop("Separation in the outcome model.", call. = FALSE)
    th <- f0$phi
  }
  rr <- min(max(sum(d$w) / d$N, 0.01), 0.99)
  start <- unname(c(th, d$link$linkfun(rr), numeric(d$Q)))
  s <- .fit_core(d, control, start)
  ord <- .sel_order(x)
  ig <- .idx_gamma(d)[ord]
  out <- list(coefficients = stats::setNames(s$xi[ig], x$u_names),
              converged = isTRUE(s$converged), iterations = s$iterations,
              instruments = setdiff(xt, vn), d = d, nr = nr)
  if (!out$converged) return(out)
  nm <- c(colnames(d$X), d$dnames, paste0("resp:", c(vn, x$y_name)))
  p <- withCallingHandlers(.finish_fit(list(d = d, nr = nr,
                        names = list(xi = nm, X = colnames(d$X), V = vn),
                        ynm = x$y_name, imputation = "mean", M = 1L, design = x$des,
                        sampling = "fixed"), s),
    warning = function(w) {                       # .fit_selection() has its own
      if (startsWith(conditionMessage(w), "The weights add up")) {
        invokeRestart("muffleWarning")
      }
    })
  if (!is.null(p$vcov)) {
    out$vcov <- unname(p$vcov[ig, ig])
    out$parts <- .sand_parts(s$xi, d, nr, x$des)
  }
  i <- .idx_theta(d)
  out$outcome <- list(coefficients = p$xi[i], vcov = p$vcov[i, i])
  out$xi <- s$xi
  out$weights <- .a_obs(s$xi, d)
  out$estimates <- p$estimates
  out$se <- stats::setNames(p$se[1:3], c("Y1", "Y2", "Y3"))
  out$informative_test <- p$informative_test
  out
}

# ---- Full likelihood -----------------------------------------------------
#
# The log-likelihood of a unit depends on the parameters through the indices
# x'beta, the dispersion parameters, v'gamma_v and gamma_y. For each unit, `a` is
# the list of first derivatives with respect to these and `b` the matrix (list) of
# second derivatives, NULL for zero.

# Second derivatives of log f(Y) + h(v'gamma_v + gamma_y Y), h'' = h2, at given Y;
# k: derivatives of the score of f.
.sel_second <- function(k, h2, Y, D) {
  J <- D + 3L
  b <- matrix(vector("list", J^2), J, J)
  b[[1L, 1L]] <- k$bb
  for (i in seq_len(D)) {
    b[[1L, i + 1L]] <- k$bd[[i]]
    for (j in i:D) b[[i + 1L, j + 1L]] <- k$dd[[i]][[j]]
  }
  b[[J - 1L, J - 1L]] <- h2
  b[[J - 1L, J]] <- h2 * Y
  b[[J, J]] <- h2 * Y^2
  b
}

# Respondents: log f(y | x) + log p(y, v). `deriv = FALSE`: without a and b.
.sel_obs <- function(xi, d, deriv = TRUE) {
  s <- .split(xi, d)
  lin <- drop(d$X %*% s$beta)
  mu <- d$fam$linkinv(lin)
  e <- .eta_obs(xi, d)
  l <- d$fam$logf(d$y, mu, s$disp) + d$link$logp(e)
  if (!deriv) return(list(l = l))
  r1 <- d$link$r1(e)
  list(l = l,
       a = c(list(d$fam$kb(d$y, mu, lin, s$disp)), d$fam$kd(d$y, mu, lin, s$disp),
             list(r1, r1 * d$y)),
       b = .sel_second(d$fam$dk(d$y, mu, lin, s$disp), d$link$d1(e), d$y, d$D))
}

# Nonrespondents: log{1 - pi(z)} for rows of X, V. With T = d log[f(Y) {1 - p(Y)}],
# the first derivatives are E_0(T), the second E_0(dT) + Var_0(T).
.sel_mis <- function(xi, d, X, V, deriv = TRUE) {
  if (d$closed) return(.sel_mis_np(xi, d, X, V, deriv))
  s <- .split(xi, d)
  k <- .kernel(xi, d, X, V)
  l <- stats::plogis(k$lodds, log.p = TRUE)
  if (!deriv) return(list(l = l))
  W <- k$W0
  zero <- function(A) replace(A, W == 0, 0)      # F' / (1 - F) can be infinite there
  r0 <- zero(d$link$r0(k$E))
  f <- function(h) d$fam[[h]](k$Y, k$mu, k$eta, s$disp)
  A <- c(list(f("kb")), f("kd"), list(-r0, -r0 * k$Y))
  WA <- lapply(A, `*`, W)
  a <- lapply(WA, rowSums)
  b <- .sel_second(f("dk"), -zero(d$link$d0(k$E)), k$Y, d$D)
  for (j in seq_along(A)) for (i in seq_len(j)) {
    m <- WA[[i]] * A[[j]]
    if (!is.null(b[[i, j]])) m <- m + W * b[[i, j]]
    b[[i, j]] <- rowSums(m) - a[[i]] * a[[j]]
  }
  list(l = l, a = a, b = b)
}

# The same in closed form for a normal outcome and the probit link:
# 1 - pi(z) = pnorm(-t), t = L q, L = v'gamma_v + gamma_y mu,
# q = (1 + gamma_y^2 sigma^2)^{-1/2}. Indices: mu, log(sigma), v'gamma_v, gamma_y.
.sel_mis_np <- function(xi, d, X, V, deriv = TRUE) {
  s <- .split(xi, d)
  g <- s$gy
  s2 <- s$sigma^2
  mu <- drop(X %*% s$beta)
  L <- drop(V %*% s$gV) + g * mu
  q <- 1 / sqrt(1 + g^2 * s2)
  qs <- -g^2 * s2 * q^3                          # dq / d log(sigma)
  qg <- -g * s2 * q^3                            # dq / d gamma_y
  t <- L * q
  l <- stats::pnorm(-t, log.p = TRUE)
  if (!deriv) return(list(l = l))
  o <- rep(1, length(t))
  t1 <- list(g * q * o, L * qs, q * o, mu * q + L * qg)
  t2 <- matrix(vector("list", 16L), 4L, 4L)
  t2[[1L, 2L]] <- g * qs
  t2[[1L, 4L]] <- q + g * qg
  t2[[2L, 2L]] <- L * (-2 * g^2 * s2 * q^3 + 3 * g^4 * s2^2 * q^5)
  t2[[2L, 3L]] <- qs
  t2[[2L, 4L]] <- mu * qs + L * (-2 * g * s2 * q^3 + 3 * g^3 * s2^2 * q^5)
  t2[[3L, 4L]] <- qg
  t2[[4L, 4L]] <- 2 * mu * qg + L * (-s2 * q^3 + 3 * g^2 * s2^2 * q^5)
  r <- d$link$r0(t)
  r2 <- d$link$d0(t)
  for (j in 1:4) for (i in seq_len(j)) {
    m <- if (is.null(t2[[i, j]])) 0 else t2[[i, j]]
    t2[[i, j]] <- -r2 * t1[[i]] * t1[[j]] - r * m
  }
  list(l = l, a = lapply(t1, function(z) -r * z),
       b = t2)
}

# Scores (rows: units) and Hessian for (beta, dispersion, gamma_v, gamma_y).
.sel_scores <- function(o, X, V, m) {
  J <- length(o$a)
  one <- matrix(1, nrow(X), 1L)
  unname(do.call(cbind, lapply(seq_len(J), function(j)
    (if (j == 1L) X else if (j == J - 1L) V else one) * (m * o$a[[j]]))))
}
.sel_hess <- function(o, X, V, m) {
  J <- length(o$a)
  one <- matrix(1, nrow(X), 1L)
  Z <- c(list(X), rep(list(one), J - 3L), list(V, one))
  to <- cumsum(vapply(Z, ncol, 0L))
  at <- lapply(seq_len(J), function(j) seq(to[j] - ncol(Z[[j]]) + 1L, to[j]))
  H <- matrix(0, to[J], to[J])
  for (j in seq_len(J)) for (i in seq_len(j)) if (!is.null(o$b[[i, j]])) {
    H[at[[i]], at[[j]]] <- crossprod(Z[[i]] * (m * o$b[[i, j]]), Z[[j]])
    H[at[[j]], at[[i]]] <- t(H[at[[i]], at[[j]]])
  }
  H
}

# Parameters of the model as the functions of this file and of the core use them, and
# their derivative J with respect to the free parameters `xi` of the search.
# "heckman": the model with (v, x) in the response model.
# Otherwise, with d$tc: the search uses the response predictor v'g + gamma_y (y - c), c
# the mean of y among respondents, and v'tc = c. This is the same model. With
# v'g + gamma_y y the intercept and gamma_y are almost collinear if y is far from zero
# compared with its spread, and the search failed for a mean of 100 standard deviations.
.sel_expand <- function(xi, d) {
  p <- length(xi)
  if (!d$heckman) {
    if (is.null(d$tc)) return(list(xi = xi))
    j <- d$P + d$D + seq_along(d$tc)
    J <- diag(p)
    J[j, p] <- -d$tc
    xi[j] <- xi[j] - xi[p] * d$tc
    return(list(xi = xi, J = J))
  }
  b <- xi[seq_len(d$P)]
  gx <- p - 1L + seq_len(d$P)
  J <- matrix(0, p + d$P, p)
  J[cbind(seq_len(p - 1L), seq_len(p - 1L))] <- 1
  J[cbind(gx, seq_len(d$P))] <- -xi[p]
  J[gx, p] <- -b
  J[p + d$P, p] <- 1
  list(xi = c(xi[-p], -xi[p] * b, xi[p]), J = J, gx = gx)
}

# Effect of one (residual) standard deviation of the outcome on the response
# predictor.
.sel_sd <- function(xi, d) if (d$fam$name == "gaussian") exp(xi[d$P + 1L]) else d$sy
.sel_size <- function(xi, d) abs(xi[length(xi)]) * .sel_sd(xi, d)

# 30 nodes are exact to 1e-12 up to a size of 1 and to 1e-4 at 3 only.
.sel_nodes <- function(xi, d) {
  if (!d$fam$discrete && .sel_size(xi, d) > 1.5) d$fam <- d$fam_fine
  d
}

# Log-likelihood with scores S (respondents) and S0 (nonrespondents), gradient g,
# the sum gs of the absolute values of its summands, and Hessian H.
.sel_lik <- function(xi, d, deriv = TRUE) {
  d <- .sel_nodes(xi, d)
  e <- .sel_expand(xi, d)
  o <- .sel_obs(e$xi, d, deriv)
  u <- .sel_mis(e$xi, d, d$X0, d$V0, deriv)
  out <- list(ll = sum(.mw(d) * o$l) + sum(d$m0 * u$l))
  if (!deriv || !is.finite(out$ll)) return(out)
  S <- .sel_scores(o, d$X, d$V, .mw(d))
  S0 <- .sel_scores(u, d$X0, d$V0, d$m0)
  H <- .sel_hess(o, d$X, d$V, .mw(d)) + .sel_hess(u, d$X0, d$V0, d$m0)
  if (!is.null(e$J)) {
    H <- crossprod(e$J, H %*% e$J)
    if (d$heckman) {                             # J depends on xi
      gx <- colSums(S[, e$gx, drop = FALSE]) + colSums(S0[, e$gx, drop = FALSE])
      p <- length(xi)
      H[seq_len(d$P), p] <- H[seq_len(d$P), p] - gx
      H[p, seq_len(d$P)] <- H[seq_len(d$P), p]
    }
    S <- S %*% e$J
    S0 <- S0 %*% e$J
  }
  c(out, list(S = S, S0 = S0, g = colSums(S) + colSums(S0),
              gs = colSums(abs(S)) + colSums(abs(S0)), H = H))
}

# Eigenvalues and vectors of the scaled negative Hessian.
.sel_eigen <- function(H) {
  sc <- 1 / sqrt(pmax(abs(diag(H)), 1e-300))
  c(eigen(-(H + t(H)) / 2 * tcrossprod(sc), symmetric = TRUE), list(sc = sc))
}

# Newton's method with the absolute values of the eigenvalues, so that every step
# increases the likelihood. Steps are limited to 1 in the units of .sel_size() and
# for log-dispersions. The search ends where response is almost a step function of
# y: there the likelihood has no finite maximum in this direction.
.sel_newton <- function(xi, d, ctl) {
  p <- length(xi)
  end <- if (d$closed) 50 else 10
  cur <- .sel_lik(xi, d)
  out <- function(ok, it) list(xi = xi, ll = cur$ll, ok = ok, iter = it)
  if (!is.finite(cur$ll)) return(out(FALSE, 0L))
  for (it in seq_len(ctl$maxit)) {
    e <- .sel_eigen(cur$H)
    if (anyNA(cur$g) || anyNA(e$values)) return(out(FALSE, it))
    if (max(abs(cur$g) / (cur$gs + 1e-300)) < ctl$tol) {
      return(out(min(e$values) > -1e-8 * max(e$values), it))
    }
    ev <- pmax(abs(e$values), 1e-6 * max(abs(e$values)))
    st <- drop(e$vectors %*% (crossprod(e$vectors, cur$g * e$sc) / ev)) * e$sc
    if (!all(is.finite(st))) return(out(FALSE, it))
    st <- st / max(1, abs(st[d$P + seq_len(d$D)]), abs(st[p]) * .sel_sd(xi, d))
    dec <- sum(st * cur$g)
    low <- cur$ll - 1e-13 * abs(cur$ll)
    lam <- 1
    repeat {                                     # the full step is mostly accepted
      nw <- .sel_lik(xi + lam * st, d, deriv = lam == 1)
      if (is.finite(nw$ll) && nw$ll >= low + 1e-4 * lam * dec) break
      lam <- lam / 2
      if (lam < 1e-10) {                         # rounding floor reached
        return(out(max(abs(cur$g) / cur$gs) < 1e-6 &&
                     min(e$values) > -1e-8 * max(e$values), it))
      }
    }
    xi <- xi + lam * st
    cur <- if (lam == 1) nw else .sel_lik(xi, d)
    if (is.null(cur$H)) return(out(FALSE, it))
    if (.sel_size(xi, d) > end) return(out(FALSE, it))
  }
  out(FALSE, ctl$maxit)
}

# Starting values for several effects of one standard deviation of y: outcome model
# of the respondents, and the response model given gamma_y with predicted outcomes
# of nonrespondents.
.sel_starts <- function(d, multistart) {
  f <- d$fam$fit(d$X, d$y, d$m)
  if (f$separation) stop("Separation in the outcome model.", call. = FALSE)
  th <- f$phi
  hat <- function(X) d$fam$linkinv(drop(X %*% th[seq_len(d$P)]))
  y <- if (d$heckman) c(d$y - hat(d$X), numeric(nrow(d$X0))) else c(d$y, hat(d$X0))
  if (!is.null(d$tc)) y <- y - mean(d$y)         # the predictor of the search
  q <- if (d$heckman) d$Q - d$P else d$Q
  V <- rbind(d$V, d$V0)[, seq_len(q), drop = FALSE]
  R <- rep(1:0, c(nrow(d$X), nrow(d$X0)))
  m <- c(rep_len(.mw(d), nrow(d$X)), d$m0)
  k <- c(0, if (multistart) c(-0.5, 0.5, -1, 1, -2, 2) *
           if (d$link$name == "logit") 1.7 else 1)
  glm1 <- function(g) {
    f <- suppressWarnings(stats::glm.fit(V, R, m / mean(m), offset = g * y,
                                         family = stats::quasibinomial(d$link$name)))
    if (f$converged && max(abs(f$linear.predictors)) < 30) f$coefficients
  }
  lapply(k / .sel_sd(th, d), function(g) {
    b <- tryCatch(glm1(g), error = function(e) NULL)
    if (is.null(b) || anyNA(b)) {
      # the mean response rate at the mean of y; the columns of V are not the covariates
      # themselves (.sel_ortho), so the constant is projected on them
      b <- qr.coef(qr(V), rep(d$link$linkfun(mean(R)) - g * mean(y), nrow(V)))
      b[is.na(b)] <- 0
    }
    unname(c(th, b, g))
  })
}

# The coefficients tc with v'tc = c for all units; v contains the intercept.
.sel_centre <- function(d) {
  V <- rbind(d$V, d$V0)
  unname(qr.coef(qr(V), rep(mean(d$y), nrow(V))))
}

.sel_lik_check <- function(x) {
  if (!is.null(x$C)) {
    stop("`calib` is not used by the likelihood estimators.", call. = FALSE)
  }
  if (all(x$R)) {
    stop("There are no nonrespondents in the data; the likelihood needs them.",
         call. = FALSE)
  }
  M <- cbind(x$X, x$V)
  bad <- unique(colnames(M)[colSums(is.na(M)) > 0])
  if (length(bad)) {
    stop("The likelihood needs the covariates of all nonrespondents; missing ",
         "values in: ", paste(bad, collapse = ", "), ". With known totals use ",
         "estimator = \"calibration\".", call. = FALSE)
  }
  if (anyNA(x$w)) {
    stop("The likelihood needs the weights of all units.", call. = FALSE)
  }
}

# Columns with mean square 1 that are orthogonal over all units, M = Q solve(T): the
# search and the check for a flat likelihood then do not depend on the origin and
# scale of the covariates. Coefficients of M are T times those of Q.
.sel_ortho <- function(M) {
  q <- qr(M, tol = 1e-12)
  k <- sqrt(nrow(M))
  Q <- qr.Q(q) * k
  colnames(Q) <- colnames(M)
  list(Q = Q, T = backsolve(qr.R(q), diag(k, ncol(M))))
}

# Internal design: as .sel_design(), with nonrespondents in X0, V0 and m0. Only
# means are estimated, so N is the sum of the weights.
.sel_lik_design <- function(x, control, informative, heckman) {
  x$N <- sum(x$w)
  x$own <- "(Intercept)"
  x$TV <- NULL
  o <- .sel_design(x, control, informative)
  d <- o$d
  d$fam <- .resp_family(x$family, control$n_gh)
  d$fam_fine <- .resp_family(x$family, 4L * control$n_gh)
  gauss <- d$fam$name == "gaussian" && identical(d$fam$glm$link, "identity")
  d$closed <- gauss && d$link$name == "probit"
  if (heckman && !d$closed) {
    stop("estimator = \"heckman\" needs a normal outcome model with identity link ",
         "and link = \"probit\".", call. = FALSE)
  }
  d$heckman <- heckman
  d$method <- "mip"                              # rows for all units, no totals
  d$sy <- stats::sd(d$y)
  d$X0 <- o$nr$X
  d$V0 <- o$nr$V
  d$m0 <- if (informative) o$nr$w else rep(1, o$nr$n)
  if (heckman) {
    d$V <- cbind(d$V, d$X)
    d$V0 <- o$nr$V <- cbind(d$V0, d$X0)
    d$Q <- d$Q + d$P
  }
  list(d = d, nr = o$nr)
}

# Variables that identify gamma_y other than through the distribution of the
# outcome: covariates of the outcome model outside the response model (not for
# "heckman", see above) and covariates of the response model outside the outcome
# model, which is assumed to be additive in them.
.sel_instruments <- function(x, heckman) {
  out <- function(A, B) {
    s <- colSums(scale(A, scale = FALSE)^2)      # 0 for the intercept
    colnames(A)[colSums(qr.resid(qr(B), A)^2) > 1e-8 * s + 1e-20 * colSums(A^2)]
  }
  X <- x$X[x$R, , drop = FALSE]
  V <- x$V[x$R, , drop = FALSE]
  unique(c(if (!heckman) out(X, V), out(V, X)))
}

.sel_likelihood <- function(x, control, informative, heckman) {
  .sel_lik_check(x)
  # Without an instrument only the assumed distribution of the outcome identifies
  # gamma_y. The likelihood then usually has a maximum, but a useless one: with both
  # models correct (normal outcome, n = 2000) gamma_y had the wrong sign in 40% of
  # 400 samples, 95% intervals covered in 50%, and samples with one maximum were no
  # better than those with several. Hence an error, as in ps_nmar().
  ins <- .sel_instruments(x, heckman)
  if (!length(ins)) {
    stop("not identified: ", if (heckman)
      "\"heckman\" needs a covariate of the response model outside `outcome`" else
        "both models have the same covariates", ". Without an instrument the ",
      "effect of the outcome on response rests on the assumed distribution of the ",
      "outcome alone.", call. = FALSE)
  }
  ox <- .sel_ortho(x$X)
  ov <- .sel_ortho(x$V)
  x$X <- ox$Q
  x$V <- ov$Q
  o <- .sel_lik_design(x, control, informative, heckman)
  d <- o$d
  nr <- o$nr
  if (!heckman) d$tc <- .sel_centre(d)
  f <- lapply(.sel_starts(d, control$multistart), .sel_newton, d = d, ctl = control)
  ll <- vapply(f, `[[`, 0, "ll")
  ok <- vapply(f, `[[`, TRUE, "ok")
  best <- f[[if (any(ok)) which(ok)[which.max(ll[ok])] else which.max(ll)]]
  xi <- best$xi
  p <- length(xi)
  q <- p - d$P - d$D
  ig <- (d$P + d$D + seq_len(q))[.sel_order(x)]
  back <- diag(p)                                # to the coefficients of x and v
  back[seq_len(d$P), seq_len(d$P)] <- ox$T
  j <- d$P + d$D + seq_len(q - 1L)
  back[j, j] <- ov$T
  if (!heckman) back <- back %*% .sel_expand(xi, d)$J    # and to gamma_y times y
  par <- drop(back %*% xi)
  out <- list(coefficients = stats::setNames(par[ig], x$u_names), converged = FALSE,
              iterations = best$iter, instruments = ins, logLik = best$ll)
  # Distinct maxima, highest first
  sol <- f[ok][order(-ll[ok])]
  typ <- c(d$typ[seq_len(d$P + d$D + q - 1L)], d$typ[length(d$typ)])
  keep <- list()
  for (s in sol) {
    if (!any(vapply(keep, function(k) max(abs(k$xi - s$xi) / pmax(abs(k$xi), typ)) <
                      1e-5, TRUE))) keep <- c(keep, list(s))
  }
  if (length(keep)) {
    out$roots <- t(vapply(keep, function(s) c(drop(back %*% s$xi)[ig], s$ll),
                          numeric(q + 1L)))
    colnames(out$roots) <- c(x$u_names, "logLik")
  }
  if (!length(keep) || max(ll) > best$ll + 1e-6) {
    warning("The likelihood has no finite maximum, or its highest value is not at ",
            "one: it increases as response becomes a deterministic function of the ",
            "outcome", if (length(keep)) "; `roots` has the local maxima", ".",
            call. = FALSE)
    return(out)
  }
  cur <- .sel_lik(xi, d)
  e <- .sel_eigen(cur$H)$values
  if (min(e) < 1e-9 * max(e)) {
    warning("The likelihood is flat at its maximum: the models are not identified.",
            call. = FALSE)
    return(out)
  }
  if (length(keep) > 1L) {
    warning("The likelihood has ", length(keep), " local maxima; see `roots`. The ",
            "highest is used.", call. = FALSE)
  }
  out$converged <- TRUE
  d <- .sel_nodes(xi, d)
  P <- .sel_parts(xi, cur, d, nr, x$des)
  out$outcome <- list(coefficients = stats::setNames(par[.idx_theta(d)],
                                                     c(colnames(d$X), d$dnames)))
  V <- NULL
  if (is.null(P$Vxi)) {
    warning("Singular Hessian: standard errors are NA.", call. = FALSE)
  } else {
    V <- back %*% P$Vxi %*% t(back)
    out$vcov <- V[ig, ig]
    out$outcome$vcov <- V[.idx_theta(d), .idx_theta(d), drop = FALSE]
    dimnames(out$outcome$vcov) <- rep(list(names(out$outcome$coefficients)), 2L)
    out$parts <- P
  }
  if (heckman) out$heckman <- .sel_heckman(par, V, d, colnames(x$V))
  full <- .sel_expand(xi, d)$xi
  s <- .split(full, d)
  out$finite_ip <- all(d$fam$finite_ip(d$fam$linkinv(drop(d$X %*% s$beta)), s$disp,
                                       s$gy, d$link$name))
  sw <- .sandwich(full, d, nr, x$des, P = out$parts)
  out$estimates <- .estimators(full, d, nr, "mean")
  out$se <- if (is.null(sw)) c(Y1 = NA_real_, Y2 = NA_real_, Y3 = NA_real_) else
    sqrt(pmax(sw$var, 0))
  out$xi <- full
  out$weights <- .a_obs(full, d)
  out$d <- d
  out$nr <- nr
  out
}

# Variance parts as in .sand_parts(). For "heckman" they refer to the parameters of
# the expanded model, with inverse J A^{-1} J'. qN: scores that the respondents would
# have contributed as nonrespondents.
.sel_parts <- function(xi, cur, d, nr, des) {
  A <- .solve_eq(cur$H, diag(length(xi)))
  if (is.null(A)) return(list())
  e <- .sel_expand(xi, d)
  m <- rep_len(.mw(d), length(d$y))
  qR <- .sel_scores(.sel_obs(e$xi, d), d$X, d$V, m)
  qRc <- .sel_scores(.sel_mis(e$xi, d, d$X0, d$V0), d$X0, d$V0, d$m0)
  qN <- .sel_scores(.sel_mis(e$xi, d, d$X, d$V), d$X, d$V, m)
  Ai <- if (is.null(e$J)) A else e$J %*% A %*% t(e$J)
  a <- .a_obs(e$xi, d)
  bR <- .bfac(d$w, d)
  bRc <- .bfac(nr$w, d)
  Bbb <- sum(bR) + sum(bRc)
  inf <- !is.null(d$m)
  fixed <- is.null(des) && Bbb > 1e-8 * length(d$w)
  bx <- if (fixed && inf) colSums(qR * bR) + colSums(qRc * bRc) else
    numeric(ncol(qR))
  B <- if (!is.null(des)) .des_var(qR, qRc, qR - qN, d$w / a, d, nr, des) else
    crossprod(qR) + crossprod(qRc) - if (fixed) tcrossprod(bx) / Bbb else 0
  Bx <- if (is.null(e$J)) B else crossprod(e$J, B %*% e$J)
  # Variance of the free parameters: A J'B J A'
  list(Ai = Ai, qR = qR, qRc = qRc, qD = qR - qN, qN = qN, B = B, a = a, u = .u(d),
       ht = FALSE, it = .idx_theta(d), ig = .idx_gamma(d), bR = bR, bRc = bRc,
       Bbb = Bbb, bx = bx, fixed = fixed, inf = inf, w_nr = TRUE, own_N = TRUE,
       Vxi = A %*% Bx %*% t(A))
}

# Heckman's parameters g, rho and sigma with standard errors (delta method).
.sel_heckman <- function(xi, V, d, v_names) {
  p <- length(xi)
  j <- seq(d$P + d$D + 1L, p - 1L)
  s <- exp(xi[d$P + 1L])
  g <- xi[p]
  q <- 1 / sqrt(1 + g^2 * s^2)
  est <- c(xi[j] * q, g * s * q, s)
  D <- matrix(0, length(est), p)
  k <- seq_along(j)
  D[cbind(k, j)] <- q
  D[k, d$P + 1L] <- -xi[j] * g^2 * s^2 * q^3
  D[k, p] <- -xi[j] * g * s^2 * q^3
  D[length(j) + 1L, c(d$P + 1L, p)] <- c(g * s, s) * q^3
  D[length(j) + 2L, d$P + 1L] <- s
  se <- if (is.null(V)) NA_real_ else sqrt(pmax(diag(D %*% V %*% t(D)), 0))
  data.frame(estimate = est, se = se, row.names = c(v_names, "rho", "sigma"))
}

# ---- Means ---------------------------------------------------------------

# The mean of the modelled outcome (column named as the left side of `outcome`) is
# the one described in fit$y_mean. Other variables are weighted by w / p, with the
# estimated size of the population taken into account; these means need only the
# response model.
.mean_selection <- function(fit, Z) {
  a <- fit$weights
  est <- colSums(a * Z) / sum(a)
  se <- rep(NA_real_, length(est))
  k <- substr(fit$y_mean, 1L, 2L)
  own <- colnames(Z) == fit$input$y_name & k != "Y1"
  est[own] <- fit$estimates[[k]]
  se[own] <- fit$se[[k]]
  if (any(!own) && isFALSE(fit$finite_ip)) {     # "calibration": the core warns
    warning("E(1/p) is infinite under the fitted models, so means weighted by ",
            "w / p have no finite variance. `imputation = TRUE` avoids such ",
            "weights, but relies more on the outcome model.", call. = FALSE)
  }
  if (!is.null(fit$parts)) for (j in which(!own)) {
    d <- fit$d
    e <- Z[, j] - est[j]
    d$g <- function(y) e
    P <- fit$parts
    r <- .row_Y1(fit$xi, d, fit$nr, a, mz = numeric(fit$nr$n))
    v <- .row_var(P, r, d, fit$nr, fit$input$des)
    if (!is.null(P$qN) && P$u > 0 && is.null(fit$input$des)) {
      # finite population: covariance of the scores of nonrespondents with their own
      # z, estimated from respondents with weights (1 - p) / p
      v <- v + 2 * P$u * sum(drop(r$D %*% P$Ai) * crossprod(P$qN, (a / d$w - 1) * e))
    }
    se[j] <- sqrt(max(v, 0)) / sum(a)
  }
  list(est = est, se = se, type = ifelse(own, k, "Y1"))
}
