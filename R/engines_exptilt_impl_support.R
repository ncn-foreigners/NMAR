# Outcomes over which the expectations of nonrespondents are computed.
#
# Riddles, Kim and Im (2016) sum over the outcomes y_j of all respondents, so that the
# estimating equations cost (nonrespondents) x (respondents) operations. For large samples
# the sums over respondents are replaced by sums over the points t_g of a grid,
#   sum_j w_j u(y_j) ~ sum_g m_g u(t_g),   m_g = sum_j w_j l_g(y_j),
# where l_g interpolates from the four nearest points (cubic Lagrange polynomials). The sums
# are exact for polynomials of degree 3, and the error falls with the fourth power of the
# step. In 144 simulated samples of 3000 units the mean changed by at most 1.1e-5 standard
# deviations of the outcome (normal, t3, log-normal and exponential errors; logit, probit).
ET_GRID_STEPS <- 15    # points for each standard deviation of the outcome model
ET_EXACT_PAIRS <- 1e6  # all outcomes up to this number of pairs, except in the bootstrap
ET_MAX_PAIRS <- 1e8    # a matrix of 800 MB
ET_BLOCK <- 2e5        # elements of a matrix computed at a time

# Rows of an n x m matrix in blocks
et_blocks <- function(n, m) {
  size <- max(1L, as.integer(ET_BLOCK %/% max(1, m)))
  split(seq_len(n), (seq_len(n) - 1L) %/% size)
}

# Grid with equal steps in psi(y), an increasing function whose unit is the scale on which
# the density changes; NULL if it has no fewer points than there are distinct outcomes
et_grid_points <- function(y, psi, steps = ET_GRID_STEPS) {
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
et_masses <- function(y, w, t) {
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

# Points y, their weights w, and w2 for sums with squared weights; psi = NULL: all outcomes
et_support <- function(y, w, psi = NULL, steps = ET_GRID_STEPS) {
  t <- if (is.null(psi)) NULL else et_grid_points(y, psi, steps)
  grid <- !is.null(t)
  if (grid) {
    m <- et_masses(y, cbind(w, w^2), t)
    keep <- m[, 1L] != 0
    t <- t[keep]
    m <- m[keep, , drop = FALSE]
  } else {
    t <- unique(y)
    m <- unname(rowsum(cbind(w, w^2), match(y, t)))
  }
  list(y = t, w = m[, 1L], w2 = m[, 2L], grid = grid)
}

# Adds the points and the matrices of the outcome density at them; steps = Inf: all outcomes
et_set_support <- function(model, steps = if (isTRUE(model$exact)) Inf else ET_GRID_STEPS) {
  y <- as.numeric(model$y_1)
  w <- model$design_weights[model$respondent_mask]
  n0 <- nrow(model$data_0)
  small <- !isTRUE(model$is_bootstrap_running) && n0 * length(unique(y)) <= ET_EXACT_PAIRS
  model$support <- et_support(y, w, if (!small) model$density$grid_scale, steps)
  if (n0 * length(model$support$y) > ET_MAX_PAIRS) {
    stop(sprintf("%d nonrespondents and %d outcomes are too many for one matrix. ",
                 n0, length(model$support$y)),
         "Set a smaller `sample_size`", if (isTRUE(model$exact)) " or `exact = FALSE`", ".",
         call. = FALSE)
  }
  model$f_matrix_nieobs <- generate_conditional_density_matrix(model)
  model$C_matrix_nieobs <- generate_C_matrix(model)
  model$kernel <- et_kernel(model)
  model
}

# f(t_g | x_i) m_g / C(t_g): nonrespondents in rows, points in columns
et_kernel <- function(model, floor = .Machine$double.eps) {
  C <- pmax(abs(as.vector(model$C_matrix_nieobs)), floor)
  model$f_matrix_nieobs / rep(C, each = nrow(model$f_matrix_nieobs))
}

# Predictor of the response model for the covariates of nonrespondents (rows) and the
# outcomes of the support (columns) as two parts, a_i + b_g; theta = (intercept,
# covariates, outcome)
et_eta_parts <- function(model, theta) {
  theta <- as.numeric(theta)
  x <- as.matrix(model$data_0[, model$cols_delta, drop = FALSE])
  a <- rep(theta[1L], nrow(x))
  if (ncol(x)) a <- a + drop(x %*% theta[1L + seq_len(ncol(x))])
  t <- model$support$y
  if (is.null(t)) t <- as.numeric(model$y_1)
  list(a = a, b = theta[length(theta)] * t, t = t)
}

et_odds <- function(p) {
  p <- pmin(pmax(p, .Machine$double.eps), 1 - .Machine$double.eps)
  (1 - p) / p
}

# For each nonrespondent, up to a common positive factor: sum of the fractional weights W_g,
# sum of W_g p'/(1 - p), and sum of W_g p'/(1 - p) t_g
et_moments <- function(model, theta) {
  e <- et_eta_parts(model, theta)
  K <- if (is.null(model$kernel)) et_kernel(model) else model$kernel
  logit <- identical(model$family$name, "logit")
  if (logit) {                                   # odds exp(-a - b); exp(-a) is a common factor
    top <- max(-e$b)
    v <- exp(-e$b - top)
    V <- cbind(v, v * e$t)
    a <- exp(pmin(top - e$a, 700))
  }
  out <- matrix(0, nrow(K), 3L)
  for (i in et_blocks(nrow(K), ncol(K))) {
    k <- K[i, , drop = FALSE]
    if (logit) {
      out[i, 1L] <- k %*% v
      out[i, 2:3] <- (k / (1 + outer(a[i], v))) %*% V
    } else {
      eta <- outer(e$a[i], e$b, "+")
      p <- model$family$linkinv(eta)
      W <- k * et_odds(p)
      S <- W * model$family$mu.eta(eta) / pmax(1 - p, .Machine$double.eps)
      out[i, ] <- cbind(rowSums(W), rowSums(S), S %*% e$t)
    }
  }
  out
}

# The interpolation needs a density that changes little within one step. This fails for a
# nonrespondent far from all outcomes of respondents, about 20 residual standard deviations
# with the default step. Positive and negative terms of the sum then cancel.
et_grid_ok <- function(model, theta) {
  if (!model$support$grid) return(TRUE)
  total <- et_moments(model, theta)[, 1L]
  model$kernel <- abs(model$kernel)
  isTRUE(all(et_moments(model, theta)[, 1L] <= 2 * total))
}

# Effective number of respondents whose outcomes each nonrespondent receives
et_donors <- function(model, theta) {
  e <- et_eta_parts(model, theta)
  K <- et_kernel(model, .Machine$double.xmin)
  s <- model$support
  out <- numeric(nrow(K))
  for (i in et_blocks(nrow(K), ncol(K))) {
    W <- K[i, , drop = FALSE] * et_odds(model$family$linkinv(outer(e$a[i], e$b, "+")))
    out[i] <- rowSums(W)^2 / drop(W^2 %*% (s$w2 / s$w^2))
  }
  out
}
