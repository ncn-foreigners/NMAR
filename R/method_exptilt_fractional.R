# Fractional weights over the outcomes of respondents ----------------------
#
# method_exptilt(expectation = "fractional"): the expectations of nonrespondents in the
# mean-score equations as in Riddles, Kim and Im (2016, eq. 13 and 15), as weighted means
# over the outcomes y_j of respondents instead of integrals over the model f_1,
#   E_0{q(Y) | z_i} = sum_j W_ij q(y_j) / sum_j W_ij,
#   W_ij = w_j f_1(y_j | z_i) O(y_j, v_i) / C(y_j),   C(y) = sum_l w_l f_1(y | z_l),
# with O = (1 - p) / p and j, l respondents. They exist also where the integral does not,
# as for a log-normal outcome if response falls with it. The weights w enter all equations.
#
# Grid. The equations cost (nonrespondents) x (respondents) operations. For large samples
# the sums over respondents are replaced by sums over the points t_g of a grid,
#   sum_j w_j u(y_j) ~ sum_g m_g u(t_g),   m_g = sum_j w_j l_g(y_j),
# where l_g interpolates from the four nearest points (cubic Lagrange polynomials). The sums
# are exact for polynomials of degree 3, and the error falls with the fourth power of the
# step. In 144 simulated samples of 3000 units the mean changed by at most 1.1e-5 standard
# deviations of the outcome (normal, t3, log-normal and exponential errors; logit, probit).
#
# `d$frac` has the points t, their masses m and m2 (sums of w and w^2), logC = log C(t), the
# means mu0 of nonrespondents and the kernel K. `d$score` has the equations.

.frac_steps <- 15      # points for each standard deviation of the outcome model
.frac_pairs <- 1e6     # all outcomes up to this number of pairs, except in the bootstrap
.frac_store <- 3e7     # largest kernel that is kept in memory (240 MB)
.frac_block <- 2e5     # elements of a matrix computed at a time

# Rows of an n x m matrix in blocks
.frac_rows <- function(n, m) {
  size <- max(1L, as.integer(.frac_block %/% max(1, m)))
  split(seq_len(n), (seq_len(n) - 1L) %/% size)
}

# Grid with equal steps in psi(y), an increasing function whose unit is the scale on which
# the density changes; NULL if it has no fewer points than there are distinct outcomes
.frac_grid <- function(y, psi, steps = .frac_steps) {
  r <- range(y)
  G <- max(4, ceiling(diff(psi(r)) * steps) + 1)
  if (!is.finite(G) || G >= length(unique(y))) return(NULL)
  z <- seq(psi(r[1L]), psi(r[2L]), length.out = G)
  a <- rep(r[1L], G)
  b <- rep(r[2L], G)
  for (i in seq_len(100L)) {                     # inverse of psi by bisection
    m <- (a + b) / 2
    up <- psi(m) < z
    a[up] <- m[up]
    b[!up] <- m[!up]
  }
  t <- (a + b) / 2
  t[c(1L, G)] <- r
  if (any(diff(t) <= 0)) NULL else t
}

# m_g for each column of the weights w
.frac_masses <- function(y, w, t) {
  w <- as.matrix(w)
  first <- pmin(pmax(findInterval(y, t) - 1L, 1L), length(t) - 3L)
  node <- matrix(t[outer(first, 0:3, "+")], ncol = 4L)
  m <- matrix(0, length(t), ncol(w))
  for (q in 1:4) {
    l <- 1
    for (r in (1:4)[-q]) l <- l * (y - node[, r]) / (node[, q] - node[, r])
    s <- rowsum(l * w, first + q - 1L)
    i <- as.integer(rownames(s))
    m[i, ] <- m[i, ] + s
  }
  m
}

# Points and their masses; psi = NULL: the distinct outcomes
.frac_support <- function(y, w, psi = NULL, steps = .frac_steps) {
  t <- if (is.null(psi)) NULL else .frac_grid(y, psi, steps)
  grid <- !is.null(t)
  if (grid) {
    m <- .frac_masses(y, cbind(w, w^2), t)
    keep <- m[, 1L] != 0
    t <- t[keep]
    m <- m[keep, , drop = FALSE]
  } else {
    t <- unique(y)
    m <- unname(rowsum(cbind(w, w^2), match(y, t)))
  }
  list(t = t, m = m[, 1L], m2 = m[, 2L], grid = grid)
}

# psi of .frac_grid() for the outcome model
.frac_scale <- function(d, disp) {
  if (d$fam$discrete) return(NULL)
  sdy <- stats::sd(d$y)
  switch(d$fam$name,
    gaussian = function(y) y / exp(disp),
    lognormal = function(y) y / sdy + log(y) / exp(disp),
    exponential = function(y) y / sdy + log(y),
    Gamma = function(y) y / sdy + log(y) * exp(disp / 2),
    {                                            # half the distance of the 16% and 84% quantiles
      i <- unique(round(seq(1, length(d$y), length.out = 200L)))
      mu <- d$frac$mu1[i]
      q <- function(p) d$fam$qf(rep(stats::pnorm(p), length(i)), mu, disp)
      unit <- function(h) stats::quantile(abs(h(q(1)) - h(q(-1))) / 2, 0.1, names = FALSE)
      s <- unit(identity)
      if (!all(d$y > 0)) return(function(y) y / s)
      sl <- unit(log)
      function(y) y / s + log(y) / sl
    })
}

# log f_1(t | z) for units with means mu (rows) at the points t (columns)
.frac_logf <- function(d, mu, disp, t) {
  l <- d$fam$logf(matrix(t, length(mu), length(t), byrow = TRUE), mu, disp)
  l[is.nan(l)] <- -Inf
  l
}

# log sum_l w_l f_1(t | z_l), without underflow in gaps between the outcomes
.frac_logC <- function(d, mu, disp, t, w) {
  top <- rep(-Inf, length(t))
  s <- numeric(length(t))
  for (i in .frac_rows(length(mu), length(t))) {
    l <- t(.frac_logf(d, mu[i], disp, t))
    new <- pmax(top, .rmax(l))
    ok <- new > -Inf
    s[ok] <- s[ok] * exp(top[ok] - new[ok]) +
      drop(exp(l[ok, , drop = FALSE] - new[ok]) %*% w[i])
    top <- new
  }
  top + log(s)
}

# m_g f_1(t_g | z_i) / C(t_g), each row divided by its largest value
.frac_kernel <- function(d, mu) {
  f <- d$frac
  l <- .frac_logf(d, mu, f$disp, f$t) + rep(f$logm, each = length(mu))
  k <- exp(l - .rmax(l))
  if (f$grid) k * rep(sign(f$m), each = length(mu)) else k
}

# `d` with the points, for the outcome model in xi; steps = Inf: all outcomes
.frac_set <- function(d, xi, steps) {
  s <- .split(xi, d)
  w <- if (is.null(d$m)) rep(1, length(d$y)) else d$m
  d$frac <- list(mu1 = d$fam$linkinv(drop(d$X %*% s$beta)))
  f <- .frac_support(d$y, w, if (is.finite(steps)) .frac_scale(d, s$disp), steps)
  f$mu1 <- d$frac$mu1
  f$mu0 <- d$fam$linkinv(drop(d$X0 %*% s$beta))
  f$disp <- s$disp
  f$steps <- steps
  f$logm <- log(abs(f$m)) - .frac_logC(d, f$mu1, s$disp, f$t, w)
  d$frac <- f
  if (length(f$mu0) * length(f$t) <= .frac_store) {
    K <- lapply(.frac_rows(length(f$mu0), length(f$t)), function(i) .frac_kernel(d, f$mu0[i]))
    d$frac$K <- do.call(rbind, K)
  }
  d$score <- .frac_score
  d
}

# For rows of the kernel k and the part `a` of the response predictor without the outcome:
# means under f_0 of r0, r0 Y, lam, lam Y, D, D Y and D Y^2, D = r0' + r0 lam, as used by
# .jac_moments(), and the log of sum_g k_g O(t_g).
.frac_means <- function(k, a, gy, t, link) {
  b <- gy * t
  if (link$name == "logit" && diff(range(b)) < 500) {     # O = exp(-a) exp(-b), lam = -1
    top <- max(-b)
    v <- exp(-b - top)
    W <- k * rep(v, each = nrow(k))
    s <- rowSums(W)
    P <- 1 / (1 + outer(exp(pmin(top - a, 700)), v))
    B <- W * P
    D <- -B * P
    L <- cbind(-s, -drop(W %*% t))
    total <- top - a + log(s)
  } else {
    E <- outer(a, b, "+")
    if (link$name == "probit") {                          # each pnorm() only once
      p <- stats::pnorm(E, log.p = TRUE)
      q <- stats::pnorm(E, lower.tail = FALSE, log.p = TRUE)
      f <- stats::dnorm(E, log = TRUE)
      lo <- q - p
      r0 <- exp(f - q)
      r1 <- exp(f - p)
      d0 <- r0 * (r0 - E)
    } else {
      lo <- link$lo(E)
      r0 <- link$r0(E)
      r1 <- link$r1(E)
      d0 <- link$d0(E)
    }
    top <- .rmax(lo + log(abs(k)))
    W <- k * exp(lo - top)
    s <- rowSums(W)
    lam <- -(r0 + r1)
    B <- W * r0
    D <- W * d0 + B * lam
    L <- (W * lam) %*% cbind(1, t)
    total <- top + log(s)
  }
  cbind(cbind(B %*% cbind(1, t), L, D %*% cbind(1, t, t^2)) / s, total)
}

# The kernel of nonrespondents i, from memory or computed again
.frac_k <- function(d, i) {
  if (is.null(d$frac$K)) .frac_kernel(d, d$frac$mu0[i]) else d$frac$K[i, , drop = FALSE]
}

# .frac_means() of all nonrespondents; kept for the same xi as in .kernel_Rc()
.frac_moments <- function(xi, d) {
  if (!is.null(d$memo) && identical(d$memo$xi, xi)) return(d$memo$k)
  s <- .split(xi, d)
  a <- .vg(s, d, d$X0, d$V0)
  f <- d$frac
  m <- do.call(rbind, lapply(.frac_rows(length(a), length(f$t)), function(i)
    .frac_means(.frac_k(d, i), a[i], s$gy, f$t, d$link)))
  if (!is.null(d$memo)) {
    d$memo$xi <- xi
    d$memo$k <- m
  }
  m
}

.q_frac <- function(xi, d) {
  r1 <- d$link$r1(.eta_obs(xi, d))
  k <- .frac_moments(xi, d)
  m0 <- if (is.null(d$m0)) 1 else d$m0
  list(R = cbind(d$V * r1, d$y * r1) * .mw(d), Rc = -cbind(d$V0 * k[, 1L], k[, 2L]) * m0)
}

# Only for gamma: standard errors come from the bootstrap
.jac_frac <- function(xi, d, gamma_only = TRUE) {
  k <- .frac_moments(xi, d)
  .jac_moments(xi, d, list(b0 = k[, 1L], b1 = k[, 2L], l0 = k[, 3L], l1 = k[, 4L],
                           D0 = k[, 5L], D1 = k[, 6L], D2 = k[, 7L]))
}

# log{(1 - pi) / pi} of all units, respondents first: 1 / pi - 1 is the mean of O under the
# respondents' distribution, here with the weights k_g / sum(k)
.frac_lodds <- function(xi, d) {
  s <- .split(xi, d)
  f <- d$frac
  one <- function(k, a) .frac_means(k, a, s$gy, f$t, d$link)[, 8L] - log(rowSums(k))
  part <- function(a, kernel) unlist(lapply(.frac_rows(length(a), length(f$t)), function(i)
    suppressWarnings(one(kernel(i), a[i]))))
  c(part(.vg(s, d, d$X, d$V), function(i) .frac_kernel(d, f$mu1[i])),
    part(.vg(s, d, d$X0, d$V0), function(i) .frac_k(d, i)))
}

.frac_score <- list(name = "fractional", q = .q_frac, jac = .jac_frac, lodds = .frac_lodds)

# The interpolation needs a density that changes little within one step. This fails for a
# nonrespondent far from all outcomes of respondents, about 20 residual standard deviations
# with the default step. Positive and negative terms of the sum then cancel.
.frac_ok <- function(xi, d) {
  if (!d$frac$grid) return(TRUE)
  s <- .split(xi, d)
  a <- .vg(s, d, d$X0, d$V0)
  for (i in .frac_rows(length(a), length(d$frac$t))) {
    k <- .frac_k(d, i)
    l <- d$link$lo(outer(a[i], s$gy * d$frac$t, "+")) + log(abs(k))
    W <- exp(l - .rmax(l))
    if (!isTRUE(all(rowSums(W) <= 2 * rowSums(W * sign(k))))) return(FALSE)
  }
  TRUE
}

# Solutions from the starting values `st`: list(d, roots). The search from all starts uses a
# coarse grid and few steps, because most starts that need many steps end nowhere; the
# solutions found are then computed with the default step or all outcomes. A finer grid, then
# all outcomes, if the grid is too coarse for some nonrespondents. `once`: a bootstrap
# sample, `st` is the estimate.
.frac_solve <- function(st, xi, d, control, exact, once = FALSE) {
  q <- seq_len(ncol(st))
  roots <- function(s, d, maxit = control$maxit) {
    .tilt_roots(s, xi, d, utils::modifyList(control, list(maxit = maxit)), .gamma_mip)
  }
  big <- as.numeric(nrow(d$X0)) * length(unique(d$y)) > .frac_pairs
  o <- .frac_set(d, xi, if (exact || !(big || once)) Inf else .frac_steps)
  s <- NULL
  if (!once && nrow(st) > 1L) {
    s <- .frac_set(d, xi, .frac_steps / 3)
    s <- roots(st, if (length(s$frac$t) < length(o$frac$t)) s else o, min(control$maxit, 25L))
    if (nrow(s)) s <- roots(s[, q, drop = FALSE], o)
  }
  if (!NROW(s)) s <- roots(st, o)
  for (steps in .frac_steps * c(4, Inf)) {
    x <- if (nrow(s)) .with_gamma(xi, d, s[1L, q])
    if (!is.null(x) && .frac_ok(x, o)) break
    if (!o$frac$grid || (is.null(x) && once)) break
    o <- .frac_set(d, xi, steps)
    s <- roots(if (is.null(x)) st else s[, q, drop = FALSE], o)
  }
  list(d = o, roots = s)
}

# Weights and the weighted mean, as in the paper. The matrix K is not kept.
.frac_result <- function(out, x, check = TRUE) {
  d <- out$d
  xi <- out$xi
  a <- .a_obs(xi, d)
  out$weights <- a
  names(out$xi) <- .tilt_names(d, x)
  out$mean_y <- sum(a * d$y) / sum(a)
  if (check) .frac_check(xi, d, a)
  out$grid_points <- if (d$frac$grid) length(d$frac$t)
  out$d$frac$K <- NULL
  out
}

# Effective number of respondents whose outcomes each nonrespondent receives
.frac_donors <- function(xi, d) {
  s <- .split(xi, d)
  a <- .vg(s, d, d$X0, d$V0)
  f <- d$frac
  unlist(lapply(.frac_rows(length(a), length(f$t)), function(i) {
    k <- .frac_k(d, i)
    lo <- d$link$lo(outer(a[i], s$gy * f$t, "+"))
    W <- k * exp(lo - .rmax(lo + log(abs(k))))
    rowSums(W)^2 / drop(W^2 %*% (f$m2 / f$m^2))
  }))
}

# Solutions on which the estimate should not be based. In simulations (600 units, 48
# samples for each setting) no warning came with 18% or more respondents and a residual
# standard deviation of the outcome model of 0.03 or more.
.frac_check <- function(xi, d, a) {
  top <- max(a) / sum(a)
  if (top > max(0.1, 5 / length(a))) {
    warning(sprintf("One respondent has %.0f%% of the total weight: ", 100 * top),
            "the estimate is not reliable.", call. = FALSE)
  }
  donors <- .frac_donors(xi, d)
  few <- mean(!is.finite(donors) | donors < 3)
  if (few > 0.5) {
    warning(sprintf("For %.0f%% of the nonrespondents ", 100 * few), "fewer than 3 respondents ",
            "have an outcome that the outcome model allows, because its errors are very ",
            "small. The estimate can be biased; expectation = \"quadrature\" does not depend ",
            "on this.", call. = FALSE)
  }
}
