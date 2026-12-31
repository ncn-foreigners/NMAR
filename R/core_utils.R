# Internal utilities -------------------------------------------------------

# ---- Quadrature ----------------------------------------------------------

.jacobi_rule <- function(a, b, mass = 1) {
  K <- length(a)
  J <- diag(a, K)
  if (K > 1L) {
    k <- seq_len(K - 1L)
    J[cbind(k, k + 1L)] <- b
    J[cbind(k + 1L, k)] <- b
  }
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(x = e$values[o], w = mass * e$vectors[1L, o]^2)
}

# Gauss-Hermite rule for E f(Z), Z ~ N(0, 1) (Golub-Welsch); sum(w) = 1.
.gh_normal <- function(K) {
  g <- .jacobi_rule(rep(0, K), sqrt(seq_len(K - 1L)))
  list(z = g$x, w = g$w)
}

# Gauss-Legendre rule on [-1, 1].
.gl_rule <- function(K) {
  k <- seq_len(K - 1L)
  .jacobi_rule(rep(0, K), k / sqrt(4 * k^2 - 1), mass = 2)
}

# Rule for E f(G), G ~ Gamma(shape, 1); sum(w) = 1. Gauss-Laguerre rules are exact
# for polynomials, but not for log(G), which the score of the shape contains (error
# 0.02 for shape 1). This is the trapezoidal rule in u with log G = u - exp(-u). The
# integrand then vanishes doubly exponentially at both ends, and the error falls
# exponentially with the number of nodes. `rate`: range of rates of tilted densities,
# prop. to the density times exp(-(rate - 1) G), that the nodes must also cover. The
# number of nodes, at least K, follows from the width of the density.
.gamma_rule <- function(K, shape, rate = c(1, 1), cut = 40) {
  lx <- function(u) u - exp(-u)
  lw <- function(u, rate) shape * lx(u) - rate * exp(lx(u)) + log1p(exp(-u))
  end <- function(rate, side) {                  # density e^-cut times its maximum
    lim <- c(-log1p((cut + 60) / shape) - 4 - log1p(rate), log((shape + 100) / rate) + 4)
    m <- stats::optimize(lw, lim, rate = rate, maximum = TRUE, tol = 1e-8)
    f <- function(u) lw(u, rate) - m$objective + cut
    stats::uniroot(f, sort(c(m$maximum, lim[side])), tol = 1e-8)$root
  }
  lo <- end(max(rate, 1), 1L)
  hi <- end(min(rate, 1), 2L)
  K <- min(max(K, ceiling((hi - lo) * sqrt(shape + 4) / 0.55)), 1000)
  u <- seq(lo, hi, length.out = K)
  w <- lw(u, 1)
  w <- exp(w - max(w))
  list(x = pmax(exp(lx(u)), 1e-300), w = w / sum(w))
}

# ---- Response links, evaluated without clamping --------------------------
# p = F, q = 1 - F, logp = log F, ip = 1 / F, r1 = F' / F, r0 = F' / (1 - F),
# lo = log((1 - F) / F), d1 = r1', d0 = r0'.
.make_link <- function(link) {
  switch(link,
    logit = list(
      name = "logit",
      p = function(e) stats::plogis(e),
      q = function(e) stats::plogis(-e),
      logp = function(e) stats::plogis(e, log.p = TRUE),
      ip = function(e) 1 + exp(-e),
      r1 = function(e) stats::plogis(-e),
      r0 = function(e) stats::plogis(e),
      d1 = function(e) -stats::dlogis(e),
      d0 = function(e) stats::dlogis(e),
      lo = function(e) -e,
      linkfun = function(p) stats::qlogis(p)
    ),
    probit = list(
      name = "probit",
      p = function(e) stats::pnorm(e),
      q = function(e) stats::pnorm(-e),
      logp = function(e) stats::pnorm(e, log.p = TRUE),
      ip = function(e) exp(-stats::pnorm(e, log.p = TRUE)),
      r1 = function(e) exp(stats::dnorm(e, log = TRUE) -
                             stats::pnorm(e, log.p = TRUE)),
      r0 = function(e) exp(stats::dnorm(e, log = TRUE) -
                             stats::pnorm(-e, log.p = TRUE)),
      d1 = function(e) {
        r <- exp(stats::dnorm(e, log = TRUE) - stats::pnorm(e, log.p = TRUE))
        -r * (e + r)
      },
      d0 = function(e) {
        r <- exp(stats::dnorm(e, log = TRUE) - stats::pnorm(-e, log.p = TRUE))
        r * (r - e)
      },
      lo = function(e) stats::pnorm(-e, log.p = TRUE) -
        stats::pnorm(e, log.p = TRUE),
      linkfun = function(p) stats::qnorm(p)
    ),
    cloglog = list(
      name = "cloglog",
      p = function(e) -expm1(-exp(e)),
      q = function(e) exp(-exp(e)),
      logp = function(e) log(-expm1(-exp(e))),
      ip = function(e) 1 / (-expm1(-exp(e))),
      r1 = function(e) {
        x <- exp(e)
        out <- x / expm1(x)
        out[x == 0] <- 1
        out[!is.finite(x)] <- 0
        out
      },
      r0 = function(e) exp(e),
      d1 = function(e) {
        x <- exp(e)
        r <- x / expm1(x)
        out <- r * (1 - x - r)
        out[x < 1e-8] <- -x[x < 1e-8] / 2
        out[!is.finite(x)] <- 0
        out
      },
      d0 = function(e) exp(e),
      lo = function(e) -exp(e) - log(-expm1(-exp(e))),
      linkfun = function(p) log(-log1p(-p))
    ),
    stop("Unknown link: ", link)
  )
}

# ---- Linear algebra ------------------------------------------------------

# Row maxima.
.rmax <- function(M) M[cbind(seq_len(nrow(M)), max.col(M, "first"))]

# Solve J x = b after row and column equilibration. NULL when J is
# numerically singular.
.solve_eq <- function(J, b, tol = 1e-13) {
  b <- as.matrix(b)
  if (any(!is.finite(J)) || any(!is.finite(b))) return(NULL)
  r <- apply(abs(J), 1L, max)
  if (any(r == 0)) return(NULL)
  J <- J / r
  k <- apply(abs(J), 2L, max)
  if (any(k == 0)) return(NULL)
  J <- t(t(J) / k)
  if (rcond(J) < tol) return(NULL)
  out <- tryCatch(solve(J, b / r, tol = 0), error = function(e) NULL)
  if (is.null(out)) NULL else out / k
}

# As .solve_eq, with an SVD pseudo-inverse when J is singular (used only
# inside iterations, never for reported variances).
.solve_safe <- function(J, b) {
  out <- .solve_eq(J, b)
  if (is.null(out)) {
    s <- svd(J)
    pos <- s$d > max(dim(J)) * max(s$d) * .Machine$double.eps
    out <- s$v[, pos, drop = FALSE] %*%
      (crossprod(s$u[, pos, drop = FALSE], b) / s$d[pos])
  }
  drop(out)
}

# terms() names an interaction in the order in which a formula lists its variables, x1:x2
# or x2:x1. The names `l` of terms or columns, with those of `ref` for the same interactions.
.match_terms <- function(l, ref) {
  if (!length(l) || !length(ref)) return(l)
  key <- function(v) vapply(strsplit(v, ":", fixed = TRUE), function(p) {
    paste(sort(p), collapse = ":")
  }, "")
  i <- match(key(l), key(ref))
  new <- !is.na(i) & !l %in% ref & !ref[i] %in% l
  l[new] <- ref[i[new]]
  l
}

# Names of columns that are linear combinations of preceding columns.
.aliased <- function(M, tol = 1e-9) {
  if (!ncol(M)) return(character(0))
  sc <- sqrt(colSums(M^2))
  zero <- sc == 0
  sc[zero] <- 1
  q <- qr(t(t(M) / sc), tol = tol)
  dep <- if (q$rank < ncol(M)) q$pivot[seq(q$rank + 1L, ncol(M))] else integer(0)
  colnames(M)[sort(unique(c(dep, which(zero))))]
}

# ---- Newton solver -------------------------------------------------------

# Damped Newton for F(x) = 0, Armijo backtracking on ||F / scale||^2.
# `scale` is a function of x returning the size of the summands of F.
.newton <- function(fn, jac, x0, scale = 1, tol = 1e-10, maxit = 100L) {
  sc <- if (is.function(scale)) scale(x0) else scale
  x <- x0
  f <- fn(x)
  m <- sum((f / sc)^2)
  if (!is.finite(m)) return(list(par = x, iter = 0L, conv = FALSE, f = f))
  for (it in seq_len(maxit)) {
    if (max(abs(f / sc)) < tol) {
      return(list(par = x, iter = it - 1L, conv = TRUE, f = f))
    }
    step <- .solve_eq(jac(x), -f)
    if (is.null(step)) return(list(par = x, iter = it, conv = FALSE, f = f))
    step <- drop(step)
    lam <- 1
    repeat {
      xn <- x + lam * step
      fx <- fn(xn)
      mn <- sum((fx / sc)^2)
      if (is.finite(mn) && mn <= (1 - 1e-4 * lam) * m) break
      lam <- lam / 2
      if (lam < 1e-10) {
        ok <- max(abs(f / sc)) < 1e3 * tol          # rounding floor reached
        return(list(par = x, iter = it, conv = ok, f = f))
      }
    }
    x <- xn
    f <- fx
    m <- mn
  }
  list(par = x, iter = maxit, conv = max(abs(f / sc)) < tol, f = f)
}

# Central-difference Jacobian, used by the unit tests; `typ` holds typical parameter sizes.
.num_jac <- function(fn, x, rel = 1e-6, typ = rep(1, length(x))) {
  f0 <- fn(x)
  J <- matrix(0, length(f0), length(x))
  for (j in seq_along(x)) {
    h <- rel * max(abs(x[j]), typ[j])
    xp <- x
    xm <- x
    xp[j] <- x[j] + h
    xm[j] <- x[j] - h
    J[, j] <- (fn(xp) - fn(xm)) / (xp[j] - xm[j])
  }
  J
}

# ---- Random numbers ------------------------------------------------------

# Evaluate `expr` with a local seed; the caller's generator (kind and state)
# is restored afterwards. seed = NULL uses the caller's stream as usual.
.with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  old <- .save_rng()
  on.exit(.restore_rng(old), add = TRUE)
  set.seed(seed)
  expr
}

.save_rng <- function() {
  list(kind = RNGkind(),
       seed = get0(".Random.seed", envir = globalenv(), inherits = FALSE))
}

.restore_rng <- function(old) {
  do.call(RNGkind, as.list(old$kind))
  if (is.null(old$seed)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  } else {
    assign(".Random.seed", old$seed, envir = globalenv())
  }
}

# Apply FUN(b) for b = 1, ..., B, each with its own L'Ecuyer stream, so that
# results depend on the seed but not on the number of cores.
.replicate_streams <- function(B, FUN, seed, cores) {
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
  old <- .save_rng()
  on.exit(.restore_rng(old), add = TRUE)
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(seed)
  st <- vector("list", B)
  st[[1L]] <- get(".Random.seed", envir = globalenv())
  for (b in seq_len(B - 1L)) st[[b + 1L]] <- parallel::nextRNGStream(st[[b]])
  one <- function(b) {
    assign(".Random.seed", st[[b]], envir = globalenv())
    FUN(b)
  }
  if (cores > 1L && .Platform$OS.type == "unix") {
    parallel::mclapply(seq_len(B), one, mc.cores = cores, mc.set.seed = FALSE)
  } else {
    lapply(seq_len(B), one)
  }
}

#' Control parameters for \code{ps_nmar}
#'
#' @param n_gh Number of quadrature nodes (Gauss-Hermite for Gaussian outcomes; the
#'   smallest number for Gamma outcomes, where more are used if needed).
#' @param n_gl Number of Gauss-Legendre nodes for the respondents' cdf
#'   (goodness-of-fit tests).
#' @param maxit Maximum number of iterations of each solver.
#' @param tol Convergence tolerance: estimating equations relative to the sum
#'   of the absolute values of their summands. At most 1e-8.
#' @param multistart If TRUE, further starting values of \eqn{\gamma_y} are
#'   tried when the solver fails from the default start.
#' @return A list.
#' @noRd
ps_control <- function(n_gh = 30L, n_gl = 80L, maxit = 100L, tol = 1e-10,
                       multistart = TRUE) {
  whole <- function(v, name, min) {
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v != round(v) || v < min ||
        v > .Machine$integer.max) {
      stop("`control`: ", name, " must be a whole number of at least ", min, ".",
           call. = FALSE)
    }
    as.integer(v)
  }
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("`control`: tol must be a positive number.", call. = FALSE)
  }
  if (tol > .max_tol) {
    warning("`control`: tol = ", format(tol), " is too large, points that are not ",
            "solutions would be accepted. ", format(.max_tol), " is used.", call. = FALSE)
    tol <- .max_tol
  }
  if (!is.logical(multistart) || length(multistart) != 1L || is.na(multistart)) {
    stop("`control`: multistart must be TRUE or FALSE.", call. = FALSE)
  }
  list(n_gh = whole(n_gh, "n_gh", 5L), n_gl = whole(n_gl, "n_gl", 5L),
       maxit = whole(maxit, "maxit", 1L), tol = tol, multistart = multistart)
}

# With 1e-6 some starts ended close to the solution and counted as a second one, with
# 0.01 the mean was off in the third digit, with 1 the starts themselves were accepted.
.max_tol <- 1e-8
