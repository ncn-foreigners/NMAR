# Families from distribution objects of the package distributions3 -----------

#' Outcome families from distribution objects
#'
#' Turns a distribution of the package \pkg{distributions3} into a family for
#' \code{\link{ps_nmar}}. One parameter depends on the covariates through a
#' linear predictor; the others are constants.
#'
#' @details
#' \code{dist} is a function that returns a distribution object. Its first
#' argument is the parameter that depends on the covariates; all further
#' arguments are estimated as constants on the scale of the links in \code{aux},
#' unless they are given in \code{fixed}. The function must accept vectors. The
#' first parameter need not be the mean: \code{Y1} is not affected, \code{Y2},
#' \code{Y3} and \code{predict()} use the mean of the distribution.
#'
#' The package needs \code{log_pdf()}, \code{score()}, \code{cdf()},
#' \code{quantile()} and \code{random()} for the distribution. The fallback of
#' \pkg{distributions3} for \code{score()} differentiates \code{log_pdf()}
#' numerically and is sufficient. Expectations of continuous variables are
#' computed with a double-exponential rule on the probability scale, those of
#' discrete variables by summation.
#'
#' \strong{Tails.} With \code{model = "respondents"} the distribution of
#' nonrespondents exists only if \eqn{E_R(1/p)} is finite. For the logit link
#' this requires that \eqn{\exp(-\gamma_y Y)} has a finite mean, which fails for
#' heavy-tailed distributions (e.g. log-normal) and for others if \eqn{\gamma_y} is too
#' negative. With \code{model = "sample"} the distributions of respondents and
#' nonrespondents always exist, but the calibration equations and \code{Y1} have a
#' finite variance only under the same type of condition for the distribution in
#' the sample. A warning is given in both cases. Often it is more plausible that
#' response depends on the logarithm of a skewed outcome; then model
#' \code{log(y)} and use \code{target = exp}.
#'
#' @param dist Function returning a distribution object, see Details.
#' @param link Link of the first parameter: name or \code{"link-glm"} object, see
#'   \code{\link[stats]{make.link}}.
#' @param aux Named character vector with the links of the other parameters.
#'   Default \code{"log"}.
#' @param fixed Named list of parameters that are not estimated.
#' @param start Optional named vector of starting values of the other parameters
#'   on their original scale. Default 1.
#' @param name Name used in the output.
#' @return Object of class \code{"ps_family"}.
#' @examples
#' if (requireNamespace("distributions3", quietly = TRUE)) {
#'   # negative binomial with mean mu
#'   nb <- ps_family(function(mu, size) distributions3::NegativeBinomial(mu = mu, size = size),
#'                   link = "log")
#'   # beta with mean mu and precision phi
#'   ps_family(function(mu, phi) distributions3::Beta(mu * phi, (1 - mu) * phi),
#'             link = "logit")
#'   set.seed(1)
#'   n <- 800
#'   d <- data.frame(x = rnorm(n), v = rbinom(n, 1, 0.5))
#'   d$y <- rnbinom(n, mu = exp(1 + 0.4 * d$x + 0.1 * d$v), size = 2)
#'   totals <- c("(Intercept)" = n, x = sum(d$x), v = sum(d$v))
#'   d$y[runif(n) > plogis(1.2 - 0.2 * d$y)] <- NA
#'   ps_nmar(y ~ x + v, ~ v, d, totals, family = nb, imputation = "mean")
#' }
#' @noRd
ps_family <- function(dist, link = "identity", aux = NULL, fixed = NULL,
                      start = NULL, name = NULL) {
  if (!requireNamespace("distributions3", quietly = TRUE)) {
    stop("ps_family() needs the package distributions3.")
  }
  if (!is.function(dist)) stop("`dist` must be a function.")
  fo <- setdiff(names(formals(dist)), "...")
  if (!length(fo)) stop("`dist` needs at least one argument.")
  bad <- setdiff(c(names(aux), names(fixed), names(start)), fo[-1L])
  if (length(bad)) stop("Not among the other parameters of `dist`: ",
                        paste(bad, collapse = ", "), ".")
  fixed <- as.list(fixed)
  if (length(fixed) && is.null(names(fixed))) stop("`fixed` must be named.")
  free <- setdiff(fo[-1L], names(fixed))
  ax <- stats::setNames(rep("log", length(free)), free)
  k <- intersect(names(aux), free)
  ax[k] <- aux[k]
  st <- stats::setNames(rep(1, length(free)), free)
  st[names(start)] <- start
  lk <- if (inherits(link, "link-glm")) link else stats::make.link(link)
  la <- lapply(ax, stats::make.link)
  if (is.null(name)) {
    e <- tryCatch(class(do.call(dist, c(list(lk$linkinv(0.1)), as.list(st), fixed)))[1L],
                  error = function(e) "distribution")
    name <- e
  }
  structure(list(family = name, link = lk$name, dist = dist, lk = lk, la = la,
                 aux = ax, fixed = fixed, start = st), class = "ps_family")
}

#' @exportS3Method
#' @noRd
print.ps_family <- function(x, ...) {
  cat("Family ", x$family, " (distribution object), link: ", x$link, "\n", sep = "")
  if (length(x$aux)) cat("Constant parameters: ", paste0(names(x$aux), " (", x$aux, ")",
                                                         collapse = ", "), "\n", sep = "")
  if (length(x$fixed)) cat("Fixed: ", paste0(names(x$fixed), " = ",
    vapply(x$fixed, format, ""), collapse = ", "), "\n", sep = "")
  invisible(x)
}

# Double-exponential rule for integrals over u in (0, 1): log(u), log(1 - u) and
# weights, reaching u = exp(-reach) at both ends.
.de_rule <- function(K, reach = 45) {
  tm <- asinh(reach / pi)
  t <- seq(-tm, tm, length.out = K)
  e <- pi * sinh(t)
  lu <- -log1p(exp(-e))
  lv <- -log1p(exp(e))
  list(lu = lu, lv = lv, w = (t[2L] - t[1L]) * pi * cosh(t) * exp(lu + lv))
}

# Quantiles for log(u) (left half) and log(1 - u) (right half): n x K. Some
# quantile functions do not support log.p or lower.tail.
.dist_q <- function(D, lu, lv) {
  get <- function(p, ...) tryCatch(suppressWarnings(matrix(as.numeric(
    stats::quantile(D, p, elementwise = FALSE, drop = FALSE, ...)), length(D))),
    error = function(e) matrix(NaN, length(D), length(p)))
  q <- function(p, low) {
    m <- get(p, lower.tail = low, log.p = TRUE)
    if (any(is.nan(m))) m <- get(exp(p), lower.tail = low)
    if (any(is.nan(m))) m <- get(if (low) exp(p) else -expm1(p))
    m
  }
  l <- lu < lv
  out <- matrix(0, length(D), length(lu))
  if (any(l)) out[, l] <- q(lu[l], TRUE)
  if (any(!l)) out[, !l] <- q(lv[!l], FALSE)
  out
}

.dist_family <- function(f, n_gh) {
  d3 <- asNamespace("distributions3")
  J <- length(f$la)
  linkinv <- f$lk$linkinv
  aux <- function(disp) stats::setNames(lapply(seq_len(J), function(j)
    f$la[[j]]$linkinv(disp[j])), names(f$la))
  mk0 <- function(eta, disp) {
    n <- length(eta)
    a <- lapply(c(aux(disp), f$fixed), rep_len, n)
    D <- do.call(f$dist, c(list(linkinv(eta)), a))
    if (!d3$is_distribution(D) || length(D) != n) {
      stop("`dist` must return a distribution object with one element per unit.",
           call. = FALSE)
    }
    D
  }
  mk <- function(mu, disp) mk0(f$lk$linkfun(mu), disp)
  discrete <- isTRUE(d3$is_discrete(mk0(f$lk$linkfun(linkinv(0.1)),
    vapply(seq_len(J), function(j) f$la[[j]]$linkfun(f$start[j]), 0)))[1L])
  # Scores with respect to (eta, disp): scores of the native parameters times the
  # derivatives of these parameters, the latter by central differences.
  scores <- function(Y, eta, disp) {
    n <- length(eta)
    dm <- dim(Y)
    K <- length(Y) / n
    D <- mk0(eta, disp)
    i <- if (K > 1) rep(seq_len(n), K) else seq_len(n)
    S <- as.matrix(d3$score(if (K > 1) mk0(eta[i], disp) else D, as.vector(Y),
                            drop = FALSE))
    P0 <- unclass(D)
    pn <- names(P0)[vapply(P0, is.numeric, TRUE)]
    S <- S[, pn, drop = FALSE]
    S[!is.finite(S)] <- 0
    pm <- function(e, s) {
      P <- unclass(mk0(e, s))
      do.call(cbind, lapply(P[pn], as.numeric))
    }
    lapply(0:J, function(j) {
      if (j == 0L) {
        h <- 1e-5 * pmax(abs(eta), 1)
        G <- (pm(eta + h, disp) - pm(eta - h, disp)) / (2 * h)
      } else {
        h <- 1e-5 * max(abs(disp[j]), 1)
        e <- replace(numeric(J), j, h)
        G <- (pm(eta, disp + e) - pm(eta, disp - e)) / (2 * h)
      }
      v <- rowSums(S * G[i, , drop = FALSE])
      if (is.null(dm)) v else matrix(v, dm[1L], dm[2L])
    })
  }
  out <- list(name = f$family, glm = f, linkinv = linkinv, mueta = f$lk$mu.eta, D = J,
              dnames = if (J) unname(ifelse(f$aux == "identity", names(f$la),
                                            paste0(f$aux, "(", names(f$la), ")"))),
              discrete = discrete)
  out$logf <- function(y, mu, disp) {
    n <- length(mu)
    if (is.null(dim(y))) return(as.numeric(d3$log_pdf(mk(mu, disp), y, elementwise = TRUE)))
    i <- rep(seq_len(n), ncol(y))
    matrix(as.numeric(d3$log_pdf(mk(mu[i], disp), as.vector(y), elementwise = TRUE)), n)
  }
  out$check <- function(y) {
    if (discrete && any(y != round(y))) stop("The family needs integer outcomes.")
  }
  # ML by BFGS and Newton steps
  out$fit <- function(X, y, m = NULL, start = NULL) {
    m <- if (is.null(m)) rep(1, length(y)) else m / mean(m)
    p <- ncol(X)
    ll <- function(b) {
      v <- tryCatch(suppressWarnings(sum(m * as.numeric(d3$log_pdf(
        mk0(drop(X %*% b[seq_len(p)]), b[p + seq_len(J)]), y, elementwise = TRUE)))),
        error = function(e) NA_real_)
      if (is.finite(v)) v else -1e300
    }
    U <- function(b) {
      k <- suppressWarnings(scores(y, drop(X %*% b[seq_len(p)]), b[p + seq_len(J)]))
      cbind(X * (k[[1L]] * m), do.call(cbind, lapply(k[-1L], `*`, m)))
    }
    gr <- function(b) tryCatch(colSums(U(b)), error = function(e) numeric(length(b)))
    if (is.null(start)) {
      a0 <- vapply(seq_len(J), function(j) f$la[[j]]$linkfun(f$start[j]), 0)
      one <- which(colSums(X != 1) == 0)[1L]
      z <- f$lk$linkfun(pmax(pmin(y, max(y)), min(y)))
      ok <- is.finite(z)
      b0 <- if (sum(ok) > p) stats::lm.wfit(X[ok, , drop = FALSE], z[ok], m[ok])$coefficients else
        numeric(p)
      b0[is.na(b0)] <- 0
      b1 <- numeric(p)
      if (!is.na(one)) {
        mz <- f$lk$linkfun(sum(m * y) / sum(m))
        if (is.finite(mz)) b1[one] <- mz
      }
      S0 <- list(c(b0, a0), c(b1, a0))
      if (!discrete && J) {                       # scale from the residual spread
        s0 <- log(max(stats::sd(y), 1e-8))
        S0 <- c(S0, lapply(S0, function(s) {
          j <- which(f$aux == "log")[1L]
          if (!is.na(j)) s[p + j] <- s0
          s
        }))
      }
      start <- S0[[which.max(vapply(S0, ll, 0))]]
    }
    sc <- c(1 / pmax(sqrt(colMeans(X^2)), 1e-300), rep(1, J))
    o <- stats::optim(start / sc, function(b) -ll(b * sc), function(b) -gr(b * sc) * sc,
                      method = "BFGS", control = list(maxit = 1000L, reltol = 1e-14))
    b <- o$par * sc
    conv <- FALSE
    for (it in 1:15) {
      g <- gr(b)
      if (max(abs(g) / (colSums(abs(U(b))) + 1e-300)) < 1e-8) {
        conv <- TRUE
        break
      }
      H <- .num_jac(gr, b, typ = sc)
      st <- .solve_eq((H + t(H)) / 2, -g)
      if (is.null(st)) break
      nb <- b + drop(st)
      if (ll(nb) < ll(b) - 1e-8 * abs(ll(b))) break
      b <- nb
    }
    list(phi = unname(b), conv = conv, separation = FALSE)
  }
  # reach of the rule: slope s of log(1 / p) against -log(u) in the tail; the
  # integrand behaves as u^(-s)
  lp <- function(D, y) matrix(as.numeric(d3$log_pdf(D, y, elementwise = FALSE,
                                                    drop = FALSE)), length(D))
  bulk <- function(D) {                          # integers with nearly all mass
    q <- suppressWarnings(as.matrix(stats::quantile(D, c(1e-9, 1 - 1e-9),
      elementwise = FALSE, drop = FALSE)))
    c(min(q[, 1L]), max(q[, 2L]))
  }
  slope <- function(mu, disp, gy) {
    if (gy == 0) return(rep(0, length(mu)))
    D <- mk(mu, disp)
    if (discrete) {                              # from log f at y, 2 y and 4 y
      b <- bulk(D)
      h <- 4 * (b[2L] - b[1L]) + 40
      y <- if (gy < 0) b[2L] + h * c(1, 2, 4) else b[1L] - h * c(1, 2, 4)
      l <- lp(D, y)
      s <- function(i, j) {
        v <- abs(gy) * abs(y[j] - y[i]) / (l[, i] - l[, j])
        ifelse(l[, i] == -Inf, 0, v)
      }
      s1 <- s(1L, 2L)
      s2 <- s(2L, 3L)
      s2[!is.finite(s2)] <- Inf
      return(ifelse(s2 > 1.2 * pmax(s1, 1e-3) & s2 > 0.05, Inf, pmax(s2, 0)))
    }
    l <- c(200, 400)
    q <- if (gy < 0) .dist_q(D, -exp(-l), -l) else .dist_q(D, -l, -exp(-l))
    s <- -gy * (q[, 2L] - q[, 1L]) / diff(l)
    # accelerating growth: heavy tail
    l3 <- c(50, 100)
    q3 <- if (gy < 0) .dist_q(D, -exp(-l3), -l3) else .dist_q(D, -l3, -exp(-l3))
    s3 <- -gy * (q3[, 2L] - q3[, 1L]) / diff(l3)
    s[!is.finite(s)] <- Inf
    s3[!is.finite(s3)] <- 0
    ifelse(s > 1.2 * pmax(s3, 1e-3) & s > 0.05, Inf, pmax(s, 0))
  }
  out$finite_ip <- function(mu, disp, gy, link, k = 1) {
    if (gy == 0) return(rep(TRUE, length(mu)))
    s <- slope(mu, disp, gy)
    if (link == "probit") {                      # 1/p grows like exp(e^2 / 2)
      sup <- .dist_q(mk(mu, disp), c(-300, -1e-130), c(-1e-130, -300))
      e <- if (gy < 0) sup[, 2L] else sup[, 1L]
      return(k * gy^2 * e^2 / 2 < 300 | s == 0)
    }
    k * s < 1
  }
  K0 <- max(61L, 2L * n_gh + 1L)
  out$nodes <- function(mu, disp, gy, K = K0) {
    D <- mk(mu, disp)
    n <- length(mu)
    s <- if (gy == 0) 0 else {
      a <- slope(mu, disp, gy)
      max(0, a[is.finite(a) & a < 1])
    }
    reach <- min(45 / (1 - min(s, 0.94)), 700)
    if (discrete) {                              # extend until f exp(-gy y) < 1e-17
      b <- bulk(D)
      far <- function(y) {
        l <- lp(D, y) - gy * (y - if (gy < 0) b[2L] else b[1L])
        max(l) < -39 || !is.finite(max(l))
      }
      st <- max(5, (b[2L] - b[1L]) / 4)
      hi <- b[2L]
      while (!far(hi)) {
        hi <- ceiling(hi + st)
        if (hi - b[1L] > 20000) stop("The support of the distribution is too large ",
                                     "to enumerate.", call. = FALSE)
      }
      lo <- b[1L]
      while (!far(lo) && hi - lo <= 20000) lo <- floor(lo - st)
      y <- lo:hi
      return(list(Y = matrix(y, n, length(y), byrow = TRUE), om = exp(lp(D, y))))
    }
    r <- .de_rule(K, reach)
    Y <- .dist_q(D, r$lu, r$lv)
    om <- matrix(r$w / sum(r$w), n, K, byrow = TRUE)
    bad <- !is.finite(Y)
    if (any(bad)) {
      Y[bad] <- 0
      om[bad] <- 0
    }
    list(Y = Y, om = om)
  }
  out$dq <- function(mu, disp, gy, G) nodes(mu, disp, gy, G)
  nodes <- out$nodes
  out$kb <- function(Y, mu, eta, disp) scores(Y, eta, disp)[[1L]]
  out$kd <- function(Y, mu, eta, disp) if (J) scores(Y, eta, disp)[-1L] else list()
  out$dk <- function(Y, mu, eta, disp) {
    h <- 1e-4 * pmax(abs(eta), 1)
    a <- scores(Y, eta + h, disp)
    b <- scores(Y, eta - h, disp)
    de <- lapply(seq_along(a), function(i) (a[[i]] - b[[i]]) / (2 * h))
    r <- list(bb = de[[1L]], bd = de[-1L])
    if (J) {
      dj <- lapply(seq_len(J), function(j) {
        h <- 1e-4 * max(abs(disp[j]), 1)
        e <- replace(numeric(J), j, h)
        a <- scores(Y, eta, disp + e)[-1L]
        b <- scores(Y, eta, disp - e)[-1L]
        lapply(seq_len(J), function(i) (a[[i]] - b[[i]]) / (2 * h))
      })
      r$dd <- lapply(seq_len(J), function(i) lapply(seq_len(J), function(j)
        (dj[[i]][[j]] + dj[[j]][[i]]) / 2))
    }
    r
  }
  out$cdf <- function(y, mu, disp) {
    if (discrete) stop("Tests based on the probability integral transform need a ",
                       "continuous outcome.")
    as.numeric(d3$cdf(mk(mu, disp), y, elementwise = TRUE))
  }
  out$qf <- function(u, mu, disp) {
    D <- mk(mu, disp)
    n <- length(mu)
    if (is.null(dim(u))) return(as.numeric(stats::quantile(D, u, elementwise = TRUE)))
    matrix(as.numeric(stats::quantile(mk(rep(mu, ncol(u)), disp), as.vector(u),
                                      elementwise = TRUE)), n)
  }
  out$draw_R <- function(mu, disp) {
    if (!length(mu)) return(numeric(0))
    as.numeric(d3$random(mk(mu, disp), 1L, drop = TRUE))
  }
  out$draw_0 <- function(mu, disp, vg, gy, link) {
    n <- length(mu)
    if (n == 0L) return(numeric(0))
    .draw_tilt(out, mu, disp, function(Y, i) link$lo(vg[i] + gy * Y), gy)
  }
  out
}

# One draw per row from the density prop. to f(y) exp{h(y)}: inverse cdf on a fine
# grid of quantiles (enumeration for discrete families).
.draw_tilt <- function(fam, mu, disp, h, gy = 0, G = 2001L) {
  n <- length(mu)
  out <- numeric(n)
  for (id in split(seq_len(n), ceiling(seq_len(n) / 400))) {
    if (fam$discrete) {
      nd <- fam$nodes(mu[id], disp, gy)
      Y <- nd$Y
      W <- log(nd$om)
    } else {
      nd <- if (is.null(fam$dq)) {                # families of family.R
        r <- .de_rule(G, 34)
        list(Y = fam$qf(matrix(exp(r$lu), length(id), G, byrow = TRUE), mu[id], disp),
             om = matrix(r$w, length(id), G, byrow = TRUE))
      } else fam$dq(mu[id], disp, gy, G)
      Y <- nd$Y
      W <- log(nd$om)
    }
    W <- W + h(Y, id)
    W[!is.finite(Y) | is.nan(W)] <- -Inf
    W <- exp(W - .rmax(W))
    C <- t(apply(W, 1L, cumsum))
    u <- stats::runif(length(id)) * C[, ncol(C)]
    j <- pmin(rowSums(C < u) + 1L, ncol(C))
    out[id] <- Y[cbind(seq_along(id), j)]
  }
  out
}
