# Semiparametric response model --------------------------------------------
#
# Assumptions:
#   response    logit P(R = 1 | y, z) = g(b) + gamma y with any function g of the response
#               covariates b (Kim and Yu, 2011; Shao and Wang, 2016). It does not depend
#               on the other covariates in `outcome`, the instruments;
#   data        the covariates of all nonrespondents are observed.
#
# For a given gamma the odds of nonresponse are O = alpha(b) exp(-gamma y), and
#   alpha(b) = E{w (1 - R) | b} / E{w R exp(-gamma y) | b}
# is estimated with kernel means (.semi_smoother). gamma solves
#   U(gamma) = sum w (R / p - 1) m(z) = 0,   R / p = R (1 + O),
# which has mean zero for any function m. The working model y | z, R = 1 is only used to
# choose m: a wrong one costs precision but not consistency (Uehara, Lee and Kim, 2023).
# With the moments under the working model
#   T0 = E(O), T1 = E(O y), D = E(O + O^2), D1 = E{(O + O^2) y}
# the choice is m = {T1 - c(b) T0} / D, c(b) = E_0(T1 / D | b) / E_0(T0 / D | b), E_0 the
# mean of nonrespondents. This is the efficient score for gamma if g is unknown (Shetty,
# Ma and Zhao, 2025; equation 3 in arXiv:2108.04966): the function that minimises E(O m^2) / {derivative of
# U}^2 with E_0(m | b) = 0. Because of this condition, errors in alpha(b) have no
# first-order effect on gamma. They insert a guess of g and need the correct model of y |
# z, R = 1; here alpha(b) is estimated and the model may be wrong.
#
# The mean is sum w {R y / p + (1 - R / p) q(z)} / sum w. Uehara, Lee and Kim (2023) use
# q = E_0(y | z) under the working model. Here q = {D1 + k(b) T0} / D with k(b) such that
# E_0(y - q | b) = 0: efficient under the working model, by the same argument as m, and
# consistent without it. Standard errors come from the influence function
#   R y / p + (1 - R / p) q - mean + H / A (R / p - 1) m,
#   A = -dU / d gamma = sum w R O {y - E_0(y | b)} m,  H = -sum w R O {y - E_0(y | b)} (y - q).
#
# g is any function, so continuous covariates are replaced by their ranks in each cell of
# the categorical ones: the result does not change if a covariate is transformed, and
# there are no regions with few units. In simulations with a log-normal covariate the
# equation had no solution in 17-77% of samples with a kernel on the original scale, in
# 0-2% with ranks.

.method_semiparametric <- function() {
  list(label = "semiparametric response model", needs = "outcome", fit = .fit_semi,
       mean = .mean_semi)
}

.fit_semi <- function(x, control, bandwidth = NULL) {
  R <- x$R
  if (all(R)) stop("There are no nonrespondents in the data.", call. = FALSE)
  if (!is.numeric(x$y)) stop("The outcome must be numeric, 0/1 if it is binary.",
                             call. = FALSE)
  if (stats::sd(x$y) == 0) stop("The outcome is constant among respondents.", call. = FALSE)
  if (anyNA(x$X) || anyNA(x$V)) {
    Z <- cbind(x$V, x$X)
    stop("method = \"semiparametric\" needs the covariates of all nonrespondents; missing ",
         "values in ", paste(unique(colnames(Z)[colSums(is.na(Z)) > 0]), collapse = ", "),
         ".", call. = FALSE)
  }
  if (anyNA(x$w)) stop("method = \"semiparametric\" needs the weights of all ",
                       "nonrespondents.", call. = FALSE)
  b <- .semi_covariates(x)
  s <- .semi_smoother(b$ranks, b$cell, x$w, bandwidth %||% .semi_bandwidth(b, R))
  o <- .semi_setup(x, s$S)
  .semi_overlap(s, R, b)
  r <- .semi_roots(o, control)
  out <- list(coefficients = stats::setNames(NA_real_, x$y_name), converged = FALSE,
              options = list(outcome_model = o$model),
              bandwidth = s$h, smooth_terms = b$names)
  if (!length(r)) return(out)
  if (length(r) > 1L) {
    out$roots <- matrix(r, dimnames = list(NULL, x$y_name))
    warning("The equation has several solutions; see `roots`. The one nearest to response ",
            "at random is used.", call. = FALSE)
  }
  g <- r[which.min(abs(r))]
  e <- .semi_at(o, g)
  a <- o$w[R] * (1 + e$O[R])
  top <- max(a) / sum(a)
  if (top > max(0.1, 5 / length(a))) {
    warning(sprintf("One respondent has %.0f%% of the total weight: ", 100 * top),
            "the estimate is not reliable.", call. = FALSE)
  }
  out$coefficients[] <- g
  out$converged <- TRUE
  out$weights <- a
  out$o <- o
  out$e <- e
  out$g <- data.frame(b$data, g = -log(e$alpha) - g * o$centre, check.names = FALSE)
  out$vcov <- matrix(.semi_var(x, e$O, e$m, -e$m) / e$A^2)
  out
}

# Response covariates b: `cell`, combinations of the categorical ones; `ranks`, a matrix
# with the continuous ones as weighted mid-ranks in (0, 1) within cells.
.semi_covariates <- function(x) {
  tv <- x$v_frame$terms
  v <- stats::model.frame(tv, x$data, na.action = stats::na.pass, xlev = x$v_frame$xlev)
  names(v) <- vapply(attr(tv, "variables"), .dp, "")[-1L]
  if (any(vapply(v, NCOL, 1L) > 1L)) {
    stop("Write covariates right of `|` without splines or polynomials: the response ",
         "model has any function of them.", call. = FALSE)
  }
  num <- vapply(v, function(u) is.numeric(u) && length(unique(u)) > 2L, TRUE)
  if (sum(num) > 2L) {
    stop("At most two continuous covariates can stand right of `|`, here: ",
         paste(names(v)[num], collapse = ", "), ". For more use method_exptilt(), with ",
         "splines if their effects are not linear.", call. = FALSE)
  }
  cell <- if (all(num)) rep(1L, x$n) else {
    as.integer(interaction(lapply(v[!num], factor), drop = TRUE))
  }
  bad <- setdiff(cell[!x$R], cell[x$R])
  if (length(bad)) {
    i <- match(bad[1L], cell)
    stop("There are nonrespondents but no respondents with ",
         paste(names(v)[!num], vapply(v[!num], function(u) as.character(u[i]), ""),
               sep = " = ", collapse = ", "),
         if (length(bad) > 1L) paste0(" (and ", length(bad) - 1L, " other combinations)"),
         ". Merge categories.", call. = FALSE)
  }
  ranks <- vapply(v[num], function(u) {
    for (i in split(seq_along(u), cell)) u[i] <- .semi_rank(u[i], x$w[i])
    as.numeric(u)
  }, numeric(x$n))
  list(cell = cell, ranks = ranks, names = names(v), data = v)
}

.semi_rank <- function(u, w) {
  f <- match(u, sort(unique(u)))
  a <- drop(rowsum(w, f))
  unname((cumsum(a) - a / 2) / sum(a))[f]
}

# Default bandwidths of the cells for d continuous covariates, as a share of the n units
# in the cell. The second term keeps about 8 respondents and 8 nonrespondents under the
# kernel.
.semi_bandwidth <- function(b, R) {
  d <- ncol(b$ranks)
  if (!d) return(NULL)
  n <- tapply(R, b$cell, length)
  few <- pmax(pmin(tapply(R, b$cell, sum), tapply(!R, b$cell, sum)), 1)
  as.numeric(pmin(pmax(c(0.12, 0.2)[d] * n^(-1 / (4 + d)), (8 / few)^(1 / d) / 2.5), 0.5))
}

# S(M): for each unit i and column of M, sum_j w_j K(i, j) M_j over the units of its cell,
# with a normal kernel for the ranks. `bandwidth`: one for all cells or one for each. The
# sums are computed on a grid with 5 points for each bandwidth: units are shared between
# neighbouring points, and results are interpolated.
.semi_smoother <- function(ranks, cell, w, bandwidth = NULL) {
  d <- ncol(ranks)
  n <- length(w)
  if (!d) {
    return(list(S = function(M) {
      unname(rowsum(as.matrix(M) * w, cell)[as.character(cell), , drop = FALSE])
    }, count = function(v) unname(drop(rowsum(v, cell))[as.character(cell)]), h = NULL))
  }
  cells <- split(seq_len(n), cell)
  h <- rep_len(bandwidth, length(cells))
  part <- lapply(seq_along(cells), function(k) {
    i <- cells[[k]]
    G <- min(ceiling(5 / h[k]), 500) + 1L
    pos <- ranks[i, , drop = FALSE] * (G - 1)
    lo <- pmin(floor(pos), G - 2)
    up <- pos - lo
    K <- exp(-0.5 * (outer(seq_len(G), seq_len(G), "-") / (G - 1) / h[k])^2)
    if (d == 1L) {
      list(i = i, G = G, K = K, id = c(lo + 1, lo + 2), b = c(1 - up, up))
    } else {
      l1 <- 1 - up[, 1L]
      l2 <- 1 - up[, 2L]
      at <- lo[, 1L] + 1 + G * lo[, 2L]
      list(i = i, G = G, K = K, id = c(at, at + 1, at + G, at + G + 1),
           b = c(l1 * l2, up[, 1L] * l2, l1 * up[, 2L], up[, 1L] * up[, 2L]))
    }
  })
  sums <- function(M) {
    M <- as.matrix(M)
    out <- matrix(0, n, ncol(M))
    for (p in part) {
      r <- rowsum(p$b * M[rep(p$i, length(p$b) / length(p$i)), , drop = FALSE], p$id)
      A <- matrix(0, p$G^d, ncol(M))
      A[as.integer(rownames(r)), ] <- r
      A <- if (d == 1L) p$K %*% A else
        apply(A, 2L, function(a) p$K %*% matrix(a, p$G) %*% p$K)
      for (j in seq_len(ncol(M))) {
        out[p$i, j] <- rowSums(matrix(p$b * A[p$id, j], length(p$i)))
      }
    }
    out
  }
  list(S = function(M) sums(as.matrix(M) * w), count = function(v) drop(sums(v)), h = h)
}

# Nonrespondents need respondents with similar b.
.semi_overlap <- function(s, R, b) {
  if (is.null(s$h)) return(invisible())
  few <- mean(s$count(as.numeric(R))[!R] < 3)
  if (few > 0.01) {
    warning(sprintf("For %.0f%% of the nonrespondents ", 100 * few), "there are fewer ",
            "than 3 respondents with similar values of ", paste(b$names, collapse = ", "),
            ": the estimate depends on few units.", call. = FALSE)
  }
}

# Data for the equations: y centred, 0 for nonrespondents; working model for the outcome
# of respondents, linear or logit: X beta + f(b) with any function f. X are the terms of
# the outcome model with covariates outside b. beta is the regression of y on X after
# kernel means given b are subtracted from both (Robinson, 1988), repeated with the
# weights of the logit model for 0/1 outcomes.
.semi_setup <- function(x, S) {
  R <- x$R
  w <- x$w
  binary <- all(x$y %in% c(0, 1))
  centre <- if (binary) 0 else stats::weighted.mean(x$y, w[R])
  y <- replace(numeric(x$n), R, x$y - centre)
  vb <- all.vars(x$v_frame$terms)
  inside <- vapply(x$X_term, function(l) all(all.vars(str2lang(l)) %in% vb), TRUE)
  X <- unname(x$X[, !inside, drop = FALSE])
  p <- ncol(X)
  if (sum(R) < p + 4L) stop("Too few respondents for the model.", call. = FALSE)
  v <- as.numeric(R)
  z <- y
  eta <- if (binary) rep(stats::qlogis(stats::weighted.mean(x$y, w[R])), x$n)
  for (i in seq_len(if (binary) 25L else 1L)) {
    if (binary) {
      mu <- stats::plogis(eta)
      v <- mu * (1 - mu) * R
      z <- eta + ifelse(R, (y - mu) / (mu * (1 - mu)), 0)
    }
    k <- S(cbind(z, X, 1) * v)
    k <- k[, -(p + 2L), drop = FALSE] / pmax(k[, p + 2L], 1e-300)
    E <- X - k[, -1L, drop = FALSE]
    b <- stats::lm.wfit(E[R, , drop = FALSE], (z - k[, 1L])[R], (w * v)[R])$coefficients
    new <- k[, 1L] + drop(E %*% ifelse(is.na(b), 0, b))
    if (!binary) {
      mu <- new
      break
    }
    new <- pmin(pmax(new, -6), 6)                 # groups with only 0 or only 1
    change <- max(abs(new - eta))
    eta <- new
    mu <- stats::plogis(eta)
    if (change < 1e-6) break
  }
  list(y = y, centre = centre, R = R, w = w, S = S, mu = mu,
       s2 = sum((w * (y - mu)^2)[R]) / sum(w[R]), n0 = drop(S(as.numeric(!R))),
       scale = stats::sd(x$y), model = if (binary) "logit" else "normal")
}

# Everything that depends on gamma
.semi_at <- function(o, g) {
  R <- o$R
  ey <- ifelse(R, exp(-g * o$y), 0)
  k <- o$S(cbind(ey, ey * o$y))
  alpha <- o$n0 / k[, 1L]
  O <- alpha * ey
  # moments under the working model, divided by T0
  if (o$model == "logit") {
    O1 <- alpha * exp(-g)
    T0 <- (1 - o$mu) * alpha + o$mu * O1
    t1 <- o$mu * O1 / T0
    D <- ((1 - o$mu) * alpha * (1 + alpha) + o$mu * O1 * (1 + O1)) / T0
    d1 <- o$mu * O1 * (1 + O1) / T0
    zero <- !(alpha > 0)
    t1[zero] <- 0
    D[zero] <- 1
    d1[zero] <- 0
  } else {
    v <- alpha * exp(-g * o$mu + 1.5 * g^2 * o$s2)
    t1 <- o$mu - g * o$s2
    D <- 1 + v
    d1 <- t1 + v * (o$mu - 2 * g * o$s2)
  }
  h0 <- 1 / D
  k0 <- o$S(cbind(t1 * h0, h0) * !R)
  m <- (t1 - ifelse(k0[, 2L] > 0, k0[, 1L] / k0[, 2L], 0)) * h0
  e0y <- k[, 2L] / k[, 1L]
  list(gamma = g, alpha = alpha, O = O, m = m, h0 = h0, q = d1 * h0, k0 = k0[, 2L],
       dev = ifelse(R, o$y - e0y, 0), U = sum(o$w * (O - !R) * m) / sum(o$w),
       A = sum(o$w * O * ifelse(R, o$y - e0y, 0) * m))
}

# Solutions with |gamma| sd(y) < 5. In large samples -dU / d gamma is positive at the
# solution near the true value; others are left out.
.semi_roots <- function(o, control, limit = 5, step = 0.25) {
  U <- function(g) .semi_at(o, g)$U
  gr <- seq(-limit, limit, by = step) / o$scale
  u <- vapply(gr, U, 0)
  k <- which(is.finite(u[-1L]) & is.finite(u[-length(u)]) & u[-1L] * u[-length(u)] <= 0)
  r <- vapply(k, function(i) {
    stats::uniroot(U, gr[c(i, i + 1L)], tol = control$tol / o$scale,
                   maxiter = 1000L)$root
  }, 0)
  r <- r[!duplicated(signif(r, 8L))]
  r[vapply(r, function(g) isTRUE(.semi_at(o, g)$A > 0), TRUE)]
}

# Variance of the sum over the sample of w {R (1 + O) G + F}, as an estimate of the same
# sum over the population. G, F: contributions of all units with E(G + F) = 0.
.semi_var <- function(x, O, G, F) {
  R <- x$R
  w <- x$w[R]
  a <- w * (1 + O[R])
  if (!is.null(x$des)) {
    v <- .des_var(a * G[R] + w * F[R], x$w[!R] * F[!R], a * G[R], 1 / (1 + O[R]),
                  list(rows = which(R)), list(n = sum(!R), rows = which(!R)), x$des)
  } else {
    v <- .two_phase(as.matrix(G[R]), as.matrix(-F[R]), a, w,
                    if (x$variance == "superpopulation") 0 else 1)
  }
  v[1L, 1L]
}

.mean_semi <- function(fit, Z) {
  x <- fit$input
  o <- fit$o
  e <- fit$e
  R <- o$R
  one <- function(v) {
    own <- identical(as.numeric(v), as.numeric(x$y))
    centre <- if (own) o$centre else stats::weighted.mean(v, o$w[R])
    v <- replace(numeric(x$n), R, v - centre)
    q <- if (own) e$q else numeric(x$n)
    h <- if (own) e$h0 else rep(1, x$n)
    k <- o$S(e$O * cbind(ifelse(R, v - q, 0), ifelse(R, h, 0)))
    q <- q + ifelse(k[, 2L] > 0, k[, 1L] / k[, 2L], 0) * h
    ip <- ifelse(R, 1 + e$O, 0)
    est <- stats::weighted.mean(ip * v + (1 - ip) * q, o$w)
    k <- -sum(o$w * e$O * e$dev * (v - q)) / e$A
    c(est + centre, sqrt(.semi_var(x, e$O, v - q + k * e$m, q - est - k * e$m)) / sum(o$w))
  }
  r <- vapply(seq_len(ncol(Z)), function(j) one(Z[, j]), numeric(2L))
  list(est = r[1L, ], se = r[2L, ])
}
