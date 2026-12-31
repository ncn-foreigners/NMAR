# Selection of the response model on the observed likelihood ---------------
#
# With covariates observed for the whole sample and noninformative sampling,
#   l(theta, gamma) = sum_R log f_R(y_i | z_i) + sum_R log pi(z_i)
#                     + sum_{R^c} log{1 - pi(z_i)},
# where f_R and pi follow from the outcome model of the fit (theta) and the
# candidate response model p(y, v) = F{b(y, v)'gamma}:
#   respondents' route: 1 / pi(z) = E_R{1 / p | z};
#   sample route:       pi(z) = E_S(p | z), f_R = f_S p / pi.
# With lodds = log{(1 - pi) / pi}, the last two sums are
#   sum_i (1 - R_i) lodds_i - log(1 + exp(lodds_i)).
# Expectations use fixed nodes from the starting theta0 and the density ratio
# f(y; theta) / f(y; theta0), so b(y, v) is evaluated only once per candidate.

.sel_base <- function(object, n_gh) {
  d <- object$d
  X <- object$full$X
  xi <- unname(object$xi)
  s <- .split(xi, d)
  fam <- if (!is.null(d$fam)) d$fam else .resp_family(stats::gaussian(), n_gh)
  if (inherits(fam$glm, "family") && !fam$discrete) fam <- .resp_family(fam$glm, n_gh)
  lin <- drop(X %*% s$beta)
  nd <- fam$nodes(fam$linkinv(lin), s$disp, if (d$model == "respondents") s$gy else 0)
  n <- nrow(X)
  y <- rep(NA_real_, n)
  y[d$rows] <- d$y
  lf <- function(Y, th) {
    eta <- drop(X %*% th[seq_len(d$P)])
    mu <- fam$linkinv(eta)
    disp <- th[d$P + seq_len(d$D)]
    l <- if (is.null(dim(Y))) {                  # respondents only
      v <- rep(NA_real_, n)
      v[d$rows] <- fam$logf(Y[d$rows], mu[d$rows], disp)
      v
    } else fam$logf(Y, mu, disp)
    list(l = l, mu = mu, eta = eta, disp = disp)
  }
  th0 <- xi[.idx_theta(d)]
  l0 <- lf(nd$Y, th0)$l
  list(d = d, X = X, fam = fam, Y = nd$Y, lom = log(nd$om), l0 = l0, lf = lf,
       y = y, R = object$full$R, n = n, K = ncol(nd$Y), th0 = th0, off = if (is.null(d$dX)) 0 else drop(X %*% d$dX))
}

# Unit-level log-likelihood and scores at x = (theta, gamma); Bo: b(y, v) for
# respondents (rows of the full sample), Bn: matrices for all nodes, one below the other.
# scores = "sum": the sums of the scores only. `last`: result for the same x without
# scores, to which they are added.
.sel_eval <- function(x, b, Bo, Bn, m, scores = TRUE, last = NULL) {
  if (is.null(last)) last <- .sel_eval_l(x, b, Bo, Bn, m)
  if (is.null(last) || isFALSE(scores)) return(last)
  .sel_eval_S(x, b, Bo, Bn, m, last, sums = identical(scores, "sum"))
}

.sel_eval_l <- function(x, b, Bo, Bn, m) {
  d <- b$d
  nt <- d$P + d$D
  th <- x[seq_len(nt)]
  g <- x[-seq_len(nt)]
  f <- b$lf(b$Y, th)
  E <- drop(Bn %*% g) + b$off
  dim(E) <- dim(b$Y)
  lw <- b$lom + f$l - b$l0
  R <- b$R
  eo <- drop(Bo %*% g) + (if (length(b$off) > 1L) b$off[R] else b$off)
  lse <- function(L) {
    top <- .rmax(L)
    W <- exp(L - top)
    s <- rowSums(W)
    list(l = log(s) + top, W = W / s)
  }
  samp <- d$model == "sample"
  if (samp) {
    k0 <- lse(lw + log(d$link$q(E)))
    k1 <- lse(lw + d$link$logp(E))
    lodds <- k0$l - k1$l
  } else {
    k0 <- lse(lw + d$link$lo(E))
    lodds <- k0$l
  }
  fo <- b$lf(b$y, th)
  # log f_R for respondents: outcome density (respondents' route), or
  # f_S p, whose normalising constant pi cancels against pi in the likelihood
  sp <- function(z) ifelse(z > 0, z + log1p(exp(-z)), log1p(exp(z)))
  l <- numeric(b$n)
  if (samp) {
    l[R] <- fo$l[R] + d$link$logp(eo)
    l[!R] <- (lodds - sp(lodds))[!R]
  } else {
    l <- (1 - R) * lodds - sp(lodds)
    l[R] <- l[R] + fo$l[R]
  }
  if (!is.finite(sum(l))) return(NULL)
  list(l = l * m, lodds = lodds, W0 = k0$W, E = E, eo = eo, f = f)
}

.sel_eval_S <- function(x, b, Bo, Bn, m, out, sums) {
  d <- b$d
  nt <- d$P + d$D
  g <- x[-seq_len(nt)]
  R <- b$R
  f <- out$f
  E <- out$E
  eo <- out$eo
  samp <- d$model == "sample"
  out[c("E", "eo", "f")] <- NULL
  kb <- b$fam$kb(b$Y, f$mu, f$eta, f$disp)
  kd <- b$fam$kd(b$Y, f$mu, f$eta, f$disp)
  o <- d$rows[R[d$rows]]                         # rows with an observed outcome
  kbo <- numeric(b$n)
  if (length(o)) kbo[o] <- b$fam$kb(b$y[o], f$mu[o], f$eta[o], f$disp)
  kdo <- matrix(0, b$n, d$D)
  if (d$D && length(o)) kdo[o, ] <- .cb(b$fam$kd(b$y[o], f$mu[o], f$eta[o], f$disp))
  # A: weights of the node scores with respect to theta, G: to gamma
  if (samp) {
    A <- out$W0 * (!R)
    G <- -A * d$link$r0(E)
  } else {
    u <- stats::plogis(-out$lodds) - R                  # d l / d lodds
    A <- out$W0 * u
    G <- -A * (d$link$r0(E) + d$link$r1(E))
  }
  sb <- kbo + rowSums(A * kb)
  for (j in seq_len(d$D)) kdo[, j] <- kdo[, j] + rowSums(A * kd[[j]])
  if (samp) ro <- d$link$r1(eo)
  if (sums) {
    # over the nodes first: one sum over all nodes and units has a larger rounding error,
    # which the numerical Hessian of .sel_fit() magnifies
    sg <- vapply(seq_along(g), function(j) {
      u <- rowSums(G * Bn[, j])
      if (samp) u[R] <- u[R] + Bo[, j] * ro
      sum(u * m)
    }, 0)
    out$g <- c(crossprod(b$X, sb * m), colSums(kdo * m), sg)
    return(out)
  }
  S <- matrix(0, b$n, length(x))
  S[, seq_len(d$P)] <- b$X * sb
  S[, d$P + seq_len(d$D)] <- kdo
  ig <- nt + seq_along(g)
  at <- seq_len(b$n)
  for (k in seq_len(ncol(G))) S[, ig] <- S[, ig] + Bn[at + (k - 1L) * b$n, ] * G[, k]
  if (samp) S[R, ig] <- S[R, ig] + Bo * ro
  out$S <- S * m
  out
}

# diag(sc) if the information cannot be inverted.
.sel_scale <- function(S, sc) {
  D <- diag(sc, length(sc))
  if (is.null(S) || !all(is.finite(S))) return(D)
  R <- tryCatch(chol(crossprod(S %*% D)), error = function(e) NULL)
  if (is.null(R) || rcond(R) < 1e-7) D else D %*% backsolve(R, diag(length(sc)))
}

.sel_fit <- function(b, Bo, Bn, m, start) {
  sc <- c(b$d$typ[seq_len(b$d$P + b$d$D)],
          1 / pmax(sqrt(colMeans(Bo^2)), 1e-300))
  # The search uses z with x = A z, A'IA = 1 for the information I at the start, estimated
  # from the unit scores. BFGS then starts with a good approximation of the Hessian.
  A <- .sel_scale(.sel_eval(start, b, Bo, Bn, m)$S, sc)
  last <- NULL                                   # optim() needs fn and gr at the same z
  fn <- function(z) {
    v <- .sel_eval(drop(A %*% z), b, Bo, Bn, m, FALSE)
    last <<- list(z = z, v = v)
    if (is.null(v)) 1e300 else -sum(v$l)
  }
  gr <- function(z) {
    v <- .sel_eval(drop(A %*% z), b, Bo, Bn, m, "sum", if (identical(last$z, z)) last$v)
    if (is.null(v)) numeric(length(z)) else -drop(crossprod(A, v$g))
  }
  o <- tryCatch(stats::optim(solve(A, start), fn, gr, method = "BFGS",
                             control = list(maxit = 1000L, reltol = 1e-13)),
                error = function(e) NULL)
  if (is.null(o)) return(NULL)
  sg <- function(x) {
    v <- .sel_eval(x, b, Bo, Bn, m, "sum")
    if (is.null(v)) rep(NaN, length(x)) else v$g
  }
  x <- drop(A %*% o$par)
  H <- NULL
  gs <- NULL
  for (it in 1:20) {                              # Newton polishing
    e <- .sel_eval(x, b, Bo, Bn, m)
    if (is.null(e)) return(NULL)
    H <- -.num_jac(sg, x, typ = sc)
    H <- (H + t(H)) / 2
    g <- colSums(e$S)
    gs <- max(abs(g) / (colSums(abs(e$S)) + 1e-300))
    if (gs < 1e-9) break
    st <- .solve_eq(H, g)
    if (is.null(st)) break
    xn <- x + drop(st)
    vn <- .sel_eval(xn, b, Bo, Bn, m, FALSE)
    if (is.null(vn) || sum(vn$l) < sum(e$l) - 1e-9) break
    x <- xn
  }
  ev <- tryCatch(eigen(H * tcrossprod(sc), symmetric = TRUE,
                       only.values = TRUE)$values, error = function(e) NA)
  list(x = x, e = e, H = H, conv = isTRUE(gs < 1e-6),
       pd = isTRUE(min(ev) > 1e-9 * max(ev)), rcond = min(ev) / max(ev))
}

# Design-based variance of the scores. Where the design variance misses part of
# the response variance, D_i are differences of the scores with and without
# response of the respondents.
.sel_var <- function(r, b, M, m, object) {
  des <- object$design
  V <- des$var(r$e$S)
  if (is.null(des$miss)) return(V)
  b0 <- b
  b0$R <- rep(FALSE, b$n)
  S0 <- .sel_eval(r$x, b0, M$Bo[0L, , drop = FALSE], M$Bn, m)$S
  p <- b$d$link$p(drop(M$Bo %*% r$x[-seq_len(b$d$P + b$d$D)]) +
                    (if (length(b$off) > 1L) b$off[b$R] else b$off))
  D <- (r$e$S - S0)[b$R, , drop = FALSE]
  V + crossprod(D * (des$miss[b$R] * (1 - p)), D)
}

# Is the column space of A contained in that of B?
.sel_nested <- function(A, B) {
  r <- stats::lm.fit(B, A)$residuals
  max(abs(r)) < 1e-7 * max(abs(A))
}

#' Compare response models by their likelihood
#'
#' Fits several response models by maximum likelihood, together with the outcome model of the
#' fit, and reports AIC, BIC and likelihood ratio tests.
#'
#' @details
#' \strong{Likelihood.} It is that of all observed data: who responded, and the outcomes of
#' respondents, given the covariates of all sampled units.
#'
#' \strong{What cannot be compared.} For every model in which response depends on the outcome,
#' there is one in which it depends on covariates only and that fits the data equally well
#' (Molenberghs et al., 2008). A better fit of a model with the outcome than of one with further
#' covariates is therefore no evidence for NMAR. It rests on the instruments and on the form of
#' the models. The comparison is useful for models with the same instruments, for example with
#' and without a square or an interaction. See \code{\link{nmar_sensitivity}} for the alternatives.
#'
#' \strong{Survey designs and \code{informative = TRUE}.} The likelihood is then weighted or its
#' variance is that of the design. AIC has the penalty of Lumley and Scott (2015), and the tests
#' are corrected for the design (Rao and Scott, 1984). BIC, also after Lumley and Scott, is
#' reported only if one candidate contains all others.
#'
#' @param object Result of \code{\link{nmar}} with \code{\link{method_exptilt}} or
#'   \code{\link{method_selection}} (not \code{"heckman"}). It supplies the data, the outcome
#'   model and the link. The covariates of all nonrespondents must be observed.
#' @param ... Response models as one-sided formulas. Unlike in \code{\link{nmar}}, the outcome
#'   must be written if response depends on it, for example \code{~ x + y + I(y^2)}. If the
#'   outcome is a transformation such as \code{log(y)}, write \code{.y} for it. Names of the
#'   arguments are labels. By default the response covariates without the outcome, with it, and
#'   with its square (not for binary outcomes).
#' @param data Data frame with the rows of the data of the fit, if the candidates have
#'   variables that are not in these data.
#' @return Object of class \code{"nmar_select"}: \code{table} (one row per model: parameters of the
#'   response model, log-likelihood, AIC, BIC and the mean of the outcome with expected values for
#'   nonrespondents), \code{tests} (nested models) and \code{fits} (coefficients).
#' @references
#' Lumley, T., and Scott, A. (2015). AIC and BIC for modeling with complex survey data. Journal of
#' Survey Statistics and Methodology, 3(1), 1--18. \doi{10.1093/jssam/smu021}
#'
#' Molenberghs, G., Beunckens, C., Sotto, C., and Kenward, M. G. (2008). Every missingness not at
#' random model has a missingness at random counterpart with equal fit. Journal of the Royal
#' Statistical Society, Series B, 70(2), 371--388. \doi{10.1111/j.1467-9868.2007.00640.x}
#'
#' Rao, J. N. K., and Scott, A. J. (1984). On chi-squared tests for multiway contingency tables
#' with cell proportions estimated from survey data. The Annals of Statistics, 12(1), 46--60.
#' \doi{10.1214/aos/1176346391}
#'
#' Sverchkov, M., and Pfeffermann, D. (2023). Response model selection in small area estimation
#' under not missing at random nonresponse. Calcutta Statistical Association Bulletin, 75(2),
#' 173--183. \doi{10.1177/00080683231197291}
#' @examples
#' set.seed(1)
#' d <- data.frame(age = runif(1000, 25, 64), size = 1 + rpois(1000, 1.5))
#' d$y <- 7 + 0.03 * d$age - 0.1 * d$size + rnorm(1000, 0, 0.4)
#' d$y[runif(1000) > plogis(6.3 - 0.8 * d$y + 0.1 * d$size)] <- NA
#' fit <- nmar(y ~ age + size | size, d, method = method_exptilt())
#' nmar_select(fit, "without y" = ~ size, "with y" = ~ size + y, interaction = ~ size * y)
#' @keywords tool
#' @export
nmar_select <- function(object, ..., data = NULL) {
  object <- .as_ps(object, "nmar_select()", setdiff(.tool_engines$draws, "heckman"))
  if (is.null(data)) data <- object$data
  .need_converged(object)
  d <- object$d
  nr <- object$nr
  if (nr$n == 0L) stop("The data contain no rows for nonrespondents.")
  if (!nr$cov_obs) {
    stop("nmar_select() needs the covariates of all sampled units. With ",
         "population totals only, see the J test in nmar_diagnostics().")
  }
  if (is.null(data)) {
    data <- if (!is.null(object$design$object)) object$design$object else
      tryCatch(eval(object$call$data, parent.frame()), error = function(e) NULL)
  }
  if (.is_design(data)) data <- .read_design(data)$data
  if (is.null(data) || nrow(as.data.frame(data)) != object$n) {
    stop("The data of the fit were not found; supply `data`.")
  }
  data <- as.data.frame(data)
  mods <- list(...)
  binary <- !is.null(d$fam) && d$fam$name == "binomial"
  if (!length(mods)) {
    f0 <- stats::formula(object$terms$response)
    mods <- list("without y" = f0, "with y" = stats::update(f0, ~ . + .y))
    if (!binary) mods[["with y, y^2"]] <- stats::update(f0, ~ . + .y + I(.y^2))
  }
  if (!all(vapply(mods, inherits, TRUE, "formula"))) {
    stop("Candidates must be one-sided formulas.")
  }
  lab <- names(mods)
  if (is.null(lab)) lab <- rep("", length(mods))
  no <- lab == ""
  lab[no] <- vapply(mods[no], function(f)
    paste(deparse(f[[length(f)]]), collapse = ""), "")
  lab <- make.unique(lab)

  b <- .sel_base(object, max(object$control$n_gh, 40L))
  pseudo <- !is.null(d$m) || !is.null(object$design)
  m <- if (is.null(d$m)) rep(1, b$n) else {
    if (!nr$w_obs) stop("The sampling weights of nonrespondents are needed.")
    object$full$w / mean(object$full$w)
  }
  ynm <- object$ynm
  mats <- function(f) {
    f <- stats::delete.response(stats::terms(f))
    mm <- function(yy, rows) {
      nd <- data[rows, , drop = FALSE]
      nd$.y <- yy
      if (ynm %in% names(data)) nd[[ynm]] <- yy
      mf <- stats::model.frame(f, nd, na.action = stats::na.pass, xlev = xl)
      stats::model.matrix(f, mf)
    }
    nd <- data
    nd$.y <- b$y
    xl <- stats::.getXlevels(f, stats::model.frame(f, nd,
                                                  na.action = stats::na.pass))
    Bo <- mm(b$y[b$R], b$R)
    al <- .aliased(Bo)
    Bo <- Bo[, setdiff(colnames(Bo), al), drop = FALSE]
    Bn <- do.call(rbind, lapply(seq_len(b$K), function(k)
      unname(mm(b$Y[, k], seq_len(b$n))[, colnames(Bo), drop = FALSE])))
    if (anyNA(Bn[seq_len(b$n), ])) stop("Covariates of the candidate models must be ",
                              "observed for all sampled units.")
    if (!"(Intercept)" %in% colnames(Bo)) stop("Candidates need an intercept.")
    list(Bo = Bo, Bn = Bn, aliased = al)
  }
  nt <- d$P + d$D
  gmar <- function(Bo, Bn) {
    # starting values: the fit's coefficients where names agree, else 0
    g <- stats::setNames(numeric(ncol(Bo)), colnames(Bo))
    s <- .split(unname(object$xi), d)
    v <- stats::setNames(s$gV, colnames(d$V))
    cm <- intersect(names(g), names(v))
    g[cm] <- v[cm]
    jy <- intersect(c(".y", ynm), names(g))
    if (length(jy)) g[jy[1L]] <- s$gy else
      g["(Intercept)"] <- g[["(Intercept)"]] + s$gy * mean(d$y)
    unname(g)
  }
  fits <- lapply(mods, function(f) {
    M <- mats(f)
    g0 <- gmar(M$Bo, M$Bn)
    r <- .sel_fit(b, M$Bo, M$Bn, m, c(b$th0, g0))
    if (is.null(r) || !r$conv) {
      g1 <- c(d$link$linkfun(mean(b$R)), rep(0, length(g0) - 1L))
      r <- .sel_fit(b, M$Bo, M$Bn, m, c(b$th0, g1))
    }
    if (is.null(r)) return(list(conv = FALSE, q = length(g0)))
    G <- .gmat(d, b$Y)
    e0 <- rowSums(r$e$W0 * G)
    w <- if (nr$w_obs) object$full$w else NULL
    r$mean <- if (is.null(w)) NA_real_ else
      (sum(d$w * d$g(d$y)) + sum((w * e0)[!b$R])) / .N_hat(d, nr)
    r$q <- length(g0)
    r$ll <- sum(r$e$l)
    r$coef <- stats::setNames(r$x, c(names(object$xi)[seq_len(nt)],
                                     paste0("resp:", colnames(M$Bo))))
    if (pseudo) {
      Hi <- .solve_eq(r$H, diag(length(r$x)))
      if (!is.null(Hi)) {
        Vs <- if (is.null(object$design)) crossprod(r$e$S) else
          .sel_var(r, b, M, m, object)
        r$V <- Hi %*% Vs %*% Hi
        r$tr <- sum(diag(Hi %*% Vs))
      }
    }
    k <- unique(round(seq(1, b$K, length.out = min(b$K, 5L))))
    r$span <- rbind(M$Bo, M$Bn[rep((k - 1) * b$n, each = b$n) + seq_len(b$n), , drop = FALSE])
    r
  })
  names(fits) <- lab
  gv <- function(nm) vapply(fits, function(f) if (is.null(f[[nm]])) NA_real_ else
    as.numeric(f[[nm]]), 0)
  p <- gv("q") + nt
  ok <- vapply(fits, function(f) isTRUE(f$conv), TRUE)
  ll <- ifelse(ok, gv("ll"), NA_real_)
  tab <- data.frame(par = gv("q"), logLik = ll,
                    AIC = if (pseudo) -2 * ll + 2 * gv("tr") else -2 * ll + 2 * p,
                    BIC = if (pseudo) NA_real_ else -2 * ll + log(b$n) * p,
                    mean = ifelse(ok, gv("mean"), NA_real_),
                    row.names = lab, check.names = FALSE)
  # Directions of the response parameters of the larger model z that the smaller
  # model a sets to zero, their estimate, covariance matrix and the covariance
  # matrix under simple random sampling (inverse information).
  excl <- function(a, z) {
    if (is.null(z$V)) return(NULL)
    q <- qr(as.matrix(stats::lm.fit(z$span, a$span)$coefficients))
    K <- qr.Q(q, complete = TRUE)[, -seq_len(q$rank), drop = FALSE]
    ig <- nt + seq_len(z$q)
    Hi <- .solve_eq(z$H, diag(length(z$x)))
    if (is.null(Hi)) return(NULL)
    I <- crossprod(K, Hi[ig, ig] %*% K)
    V <- crossprod(K, z$V[ig, ig] %*% K)
    De <- .solve_eq(I, V)
    if (is.null(De)) return(NULL)
    list(est = drop(crossprod(K, z$x[ig])), I = I, V = V, De = De)
  }
  maximal <- NULL
  if (pseudo) {
    big <- Filter(function(j) all(vapply(which(ok), function(i)
      i == j || (fits[[i]]$q < fits[[j]]$q &&
                   .sel_nested(fits[[i]]$span, fits[[j]]$span)), TRUE)), which(ok))
    if (length(big) && !is.null(fits[[big[1L]]]$V)) {
      M <- fits[[big[1L]]]
      maximal <- lab[big[1L]]
      tab$BIC[big[1L]] <- 0
      tab$n_eff <- NA_real_
      for (i in setdiff(which(ok), big[1L])) {
        e <- excl(fits[[i]], M)
        W <- if (!is.null(e)) .solve_eq(e$V, e$est)
        if (is.null(W)) next
        df <- M$q - fits[[i]]$q
        ne <- b$n * exp(-as.numeric(determinant(e$De)$modulus) / df)
        tab$n_eff[i] <- ne
        tab$BIC[i] <- sum(e$est * W) - df * log(ne)
      }
    }
  }
  tests <- NULL
  for (i in which(ok)) for (j in which(ok)) {
    a <- fits[[i]]
    z <- fits[[j]]
    if (a$q >= z$q || !.sel_nested(a$span, z$span)) next
    lr <- max(0, 2 * (z$ll - a$ll))
    df <- z$q - a$q
    sc <- 1
    if (!pseudo) {
      pv <- stats::pchisq(lr, df, lower.tail = FALSE)
    } else {
      pv <- NA_real_
      e <- excl(a, z)
      if (!is.null(e)) {
        t1 <- sum(diag(e$De))
        t2 <- sum(diag(e$De %*% e$De))
        sc <- t1 / df
        pv <- stats::pchisq(lr * t1 / t2, t1^2 / t2, lower.tail = FALSE)
      }
    }
    tests <- rbind(tests, data.frame(smaller = lab[i], larger = lab[j], LR = lr,
                                     df = df, scale = sc, p.value = pv))
  }
  out <- list(table = tab, tests = tests, pseudo = pseudo, maximal = maximal,
              fits = lapply(fits, function(f) f[c("coef", "conv", "pd", "rcond")]),
              n = b$n, r = length(d$y), model = d$model)
  weak <- lab[ok & !vapply(fits, function(f) isTRUE(f$pd), TRUE)]
  if (length(weak)) {
    warning("Singular information, parameters not identified: ",
            paste(weak, collapse = ", "), ".", call. = FALSE)
  }
  if (any(!ok)) warning("No convergence: ", paste(lab[!ok], collapse = ", "), ".",
                        call. = FALSE)
  class(out) <- "nmar_select"
  out
}

#' @exportS3Method
#' @noRd
print.nmar_select <- function(x, digits = 5L, ...) {
  cat("Response models compared on the observed ",
      if (x$pseudo) "pseudo-likelihood" else "likelihood", " (n = ", x$n,
      ", r = ", x$r, ")\n\n", sep = "")
  t <- x$table
  sh <- data.frame(par = t$par, logLik = round(t$logLik, 2),
                   dAIC = round(t$AIC - min(t$AIC, na.rm = TRUE), 2),
                   mean = signif(t$mean, digits), row.names = rownames(t))
  if (!x$pseudo || !is.null(x$maximal)) {
    sh <- cbind(sh[1:3], dBIC = round(t$BIC - min(t$BIC, na.rm = TRUE), 2),
                sh["mean"])
  }
  names(sh)[names(sh) == "dBIC"] <- "BIC diff."
  names(sh)[names(sh) == "dAIC"] <- "AIC diff."
  print(sh)
  if (x$pseudo && is.null(x$maximal)) {
    cat("\nNo BIC: it needs a candidate that contains all others.\n")
  }
  if (!is.null(x$tests)) {
    cat("\nLikelihood ratio tests of nested models",
        if (x$pseudo) " (corrected for the design)", ":\n", sep = "")
    s <- x$tests
    s$LR <- round(s$LR, 2)
    s$p.value <- format.pval(s$p.value, 3)
    if (!x$pseudo) s$scale <- NULL else s$scale <- round(s$scale, 2)
    print(s, row.names = FALSE)
  }
  cat("\nA model with the outcome and one with further covariates can fit equally ",
      "well;\nthe choice between them rests on the exclusion restriction, not on ",
      "the data.\n", sep = "")
  invisible(x)
}
