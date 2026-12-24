# Multiply robust calibration (Han, 2018) ----------------------------------
#
# K pairs of a model f_1k(y | x) for the outcome of respondents and a response model
# pi_k(y, x). A pair determines the law of nonrespondents, f_0k prop. to
# f_1k (1 - pi_k) / pi_k, and so the mean of the outcome,
#   m_k = mean of R a_1k(x) + (1 - R) a_0k(x),  a_1k and a_0k the means of f_1k, f_0k.
# The weights p_i of the respondents maximise sum log p_i subject to
#   sum p_i = 1,  sum p_i a_1k(x_i) = m_k for every k          (eq. 3.2),
# and the estimate is sum p_i y_i.
#
# Assumptions:
#   - units are independent and identically distributed (no survey weights), and
#     the covariates of nonrespondents are observed;
#   - both models of one pair are correct, f_1k given all covariates. A correct
#     response model with a wrong outcome model, or the reverse, is not enough;
#   - the coefficients of every response model are identified, also of wrong ones
#     (assumption 1 of the paper): a covariate that affects the outcome, but not
#     response. A response model without the outcome needs no coefficients: then
#     f_0k = f_1k;
#   - some positive weights satisfy all constraints (assumption 2). For one pair m_k
#     must be inside the range of a_1k(x) among respondents, so covariates that
#     hardly predict the outcome are not enough.
# The theorem also needs that no single weight stays large: only then sum p_i (y_i - a_1k)
# vanishes for the correct pair. This fails if in the population the maximum of the
# likelihood is on the boundary, 1 + rho'g(x) = 0 for extreme x, which conditions 10 and
# 11 of the paper exclude. For one pair it happens if a_1k is unbounded on the side to
# which the mean has to move; the largest share then decreases only like 1 / max a_1k.
# With several pairs it happens also with bounded covariates. In a simulation with one
# correct of three pairs the largest share was 9% for n = 2000 and n = 20000, and the
# standard deviation 0.10 and 0.09, against 0.05 and 0.015 for the correct pair alone.
# `max_share` has the largest share.
#
# The mean a_1k must differ between the pairs: two pairs with the same f_1k would need
# the same weighted mean to be equal to two different m_k. So at most one pair can
# have a correct outcome model, unless others contain it as a special case.
#
# The response models are estimated by calibration, sum (R / pi_k - 1) h(x) = 0, h the
# calibration variables and the covariates of the response model. With more equations
# than parameters the version "regression" of method "calib" is used. The iterations of
# "gmm" often do not converge if the response model is wrong, as some are here: with
# n = 500 in up to 18% of the bootstrap samples.
# Two things differ from the paper. The means under f_0k are computed by quadrature,
# not from L random draws (the theorem needs L -> infinity). And where the
# paper fixes the response coefficients in its simulation, they are estimated here
# unless `gamma` is given.
# The paper has no formula for the variance and uses the bootstrap, as is done here.

.method_multirobust <- function() {
  list(label = "multiply robust calibration", needs = c("calib", "outcome"),
       fit = .fit_multirobust, mean = .mean_multirobust)
}

# also_response, also_outcome: lists of one-sided formulas, the models of the other
#   pairs. One response model is used for all; without any it is that of `formula`.
# gamma: list of response coefficients of the pairs (covariates, then the outcome) that
#   are not estimated; NULL for a pair estimates them.
.fit_multirobust <- function(x, control, also_response = NULL, also_outcome = NULL,
                             gamma = NULL, B = 200L) {
  if (x$variance != "superpopulation" || any(x$w != 1)) {
    stop("method = \"multirobust\" is for independent and identically distributed ",
         "units: survey weights and designs are not supported.", call. = FALSE)
  }
  if (length(setdiff(colnames(x$C), x$own))) {
    stop("method = \"multirobust\" uses the totals of the sample.", call. = FALSE)
  }
  if (anyNA(x$C) || anyNA(x$X) || anyNA(x$V)) {
    stop("The covariates of all sampled units are needed.", call. = FALSE)
  }
  if (!is.numeric(x$y)) stop("The outcome must be numeric, 0/1 if it is binary.",
                             call. = FALSE)
  if (stats::sd(x$y) == 0) stop("The outcome is constant among respondents.",
                                call. = FALSE)
  s <- list(pairs = .mr_models(x, control, also_response, also_outcome, gamma),
            R = x$R, link = x$link, y = replace(rep(NA_real_, x$n), x$R, x$y))
  nm <- c(colnames(x$V), setdiff(x$u_names, colnames(x$V)))
  out <- list(coefficients = stats::setNames(rep(NA_real_, length(nm)), x$u_names),
              converged = FALSE, s = s, B = B)
  p <- .mr_pairs(s, control)
  if (!is.character(p)) {
    al <- .aliased(cbind(one = 1, vapply(p, `[[`, x$y, "a1")))
    if (length(al)) {
      stop("not identified: the outcome models must give different predictions, but ",
           "for respondents that of pair ", max(as.integer(al)), " is a linear ",
           "combination of the others or constant.", call. = FALSE)
    }
    f <- .mr_weights(p)
  } else f <- p
  if (is.character(f)) {
    warning(f, call. = FALSE)
    return(out)
  }
  out$converged <- TRUE
  out$coefficients[] <- p[[1L]]$gamma[match(x$u_names, nm)]
  out$weights <- f * x$n
  out$max_share <- max(f)
  out$models <- lapply(seq_along(p), function(k) {
    m <- s$pairs[[k]]
    list(response = if (m$y) stats::setNames(p[[k]]$gamma, c(colnames(m$V), x$y_name)),
         outcome = stats::setNames(p[[k]]$phi, c(colnames(m$X), m$fam$dnames)))
  })
  rhs <- function(...) {
    v <- setdiff(c(...), "(Intercept)")
    if (length(v)) paste(v, collapse = " + ") else "1"
  }
  out$roots <- do.call(rbind, lapply(seq_along(p), function(k) {
    r <- p[[k]]$roots
    if (!is.null(r)) data.frame(pair = k, solution = c(row(r)), estimate = c(r),
                                term = names(out$models[[k]]$response)[c(col(r))])
  }))
  out$pairs <- data.frame(
    response = vapply(s$pairs, function(m) rhs(if (m$y) x$y_name, colnames(m$V)), ""),
    outcome = vapply(s$pairs, function(m) rhs(colnames(m$X)), ""),
    family = vapply(s$pairs, function(m) m$fam$name, ""),
    mean = vapply(p, `[[`, 0, "mean"))
  out
}

# List of the pairs: V and C (response model without the outcome, calibration
# variables), y (is the outcome in it?), X, fam (outcome model), gamma (if given).
.mr_models <- function(x, control, also_response, also_outcome, gamma) {
  as_list <- function(f) if (inherits(f, "formula")) list(f) else f
  re <- as_list(also_response)
  ou <- as_list(also_outcome)
  K <- length(ou) + 1L
  if (length(re) && (K == 1L || !length(re) %in% c(1L, K - 1L))) {
    stop("Every pair needs its own outcome model: `also_response` must have one ",
         "formula, or as many as `also_outcome`.", call. = FALSE)
  }
  one <- inherits(x$family, c("family", "ps_family")) || !is.list(x$family)
  fam <- if (one) list(x$family) else x$family
  if (!length(fam) %in% c(1L, K)) {
    stop("`family` must be one family or a list with one for each of the ", K,
         " pairs.", call. = FALSE)
  }
  if (length(gamma) && length(gamma) != K) stop("`gamma` needs one element for each ",
                                                "pair.", call. = FALSE)
  if (!all(vapply(re, inherits, TRUE, "formula"))) {
    stop("`also_response` must contain one-sided formulas.", call. = FALSE)
  }
  first <- list(V = x$V, y = TRUE)
  re <- lapply(re, .mbc_model, x = x, arg = "also_response")
  if (length(re) == 1L) re <- rep(re, K - 1L)
  if (!length(re)) re <- rep(list(first), K - 1L)
  X <- c(list(x$X), lapply(ou, .mr_outcome, x = x))
  R <- x$R
  lapply(seq_len(K), function(k) {
    m <- if (k == 1L) first else re[[k - 1L]]
    m$X <- X[[k]]
    m$fam <- .resp_family(fam[[min(k, length(fam))]], control$n_gh)
    m$fam$check(x$y)
    m$gamma <- if (length(gamma)) gamma[[k]]
    if (!m$y || !is.null(m$gamma)) return(m)
    al <- .aliased(cbind(m$V[R, , drop = FALSE], y = x$y))
    if (length(al)) {
      stop("Linearly dependent terms in the response model of pair ", k, ": ",
           paste(al, collapse = ", "), ".", call. = FALSE)
    }
    C <- cbind(x$C, m$V[, setdiff(colnames(m$V), colnames(x$C)), drop = FALSE])
    dep <- .aliased(C[R, , drop = FALSE])
    keep <- setdiff(colnames(C), dep)
    .check_dependent(C[R, , drop = FALSE], colSums(C), keep, dep)
    m$C <- C[, keep, drop = FALSE]
    .check_totals(m$C[R, , drop = FALSE], colSums(m$C), x$n)
    if (length(keep) <= ncol(m$V)) {
      stop("not identified: all calibration variables are in the response model of ",
           "pair ", k, ". It needs a covariate (instrument) that is not in it.",
           call. = FALSE)
    }
    m
  })
}

# Model matrix of a further outcome model.
.mr_outcome <- function(f, x) {
  if (!inherits(f, "formula") || length(f) != 2L) {
    stop("`also_outcome` must contain one-sided formulas.", call. = FALSE)
  }
  if (length(intersect(all.vars(f), all.vars(x$outcome[[2L]])))) {
    stop("`also_outcome` must contain covariates only, not the outcome.", call. = FALSE)
  }
  tt <- stats::terms(f, data = x$data)
  X <- stats::model.matrix(tt, stats::model.frame(tt, x$data, na.action = stats::na.pass))
  if (anyNA(X)) stop("The covariates of all sampled units are needed.", call. = FALSE)
  if (length(al <- .aliased(X[x$R, , drop = FALSE]))) {
    stop("Linearly dependent terms in `also_outcome` among respondents: ",
         paste(al, collapse = ", "), ".", call. = FALSE)
  }
  X
}

# Both models of every pair, the predictions a_1k of respondents and the means m_k. A
# string, the reason, if one of them has no solution. `start` holds the response
# coefficients of the full sample, from which bootstrap samples start.
.mr_pairs <- function(s, control, start = NULL) {
  out <- vector("list", length(s$pairs))
  R <- s$R
  y <- s$y[R]
  for (k in seq_along(out)) {
    m <- s$pairs[[k]]
    no <- function(...) paste0("Pair ", k, " of the models: ", ...)
    f <- tryCatch(m$fam$fit(m$X[R, , drop = FALSE], y), error = function(e) NULL)
    if (is.null(f) || !f$conv || anyNA(f$phi)) {
      return(no(if (isTRUE(f$separation)) "separation in" else "no convergence of",
                " the outcome model."))
    }
    o <- if (!is.null(m$gamma)) list(coefficients = m$gamma) else
      if (!m$y) list(coefficients = numeric(ncol(m$V) + 1L)) else
        .mr_gamma(m, s, control, start[[k]])
    g <- o$coefficients
    if (is.null(g)) return(no("the calibration equations of the response model have ",
                              "no solution."))
    d <- list(P = ncol(m$X), D = m$fam$D, Q = ncol(m$V), model = "respondents",
              link = s$link, fam = m$fam)
    e <- .kernel(c(f$phi, g), d, m$X, m$V)
    if (!all(is.finite(e$lodds[!R]))) {
      return(no("they are not compatible, because the distribution of ",
                "nonrespondents does not exist."))
    }
    a1 <- rowSums(e$W1 * e$Y)
    a0 <- rowSums(e$W0 * e$Y)
    out[[k]] <- list(phi = f$phi, gamma = g, roots = o$roots, a1 = a1[R],
                     mean = (sum(a1[R]) + sum(a0[!R])) / length(R))
  }
  names(out) <- seq_along(out)
  out
}

# Response model (covariates, outcome) by method "calib"; NULL without a solution.
.mr_gamma <- function(m, s, control, start) {
  if (!is.null(start)) {
    control$start <- start
    control$multistart <- FALSE
  }
  R <- s$R
  n <- length(R)
  if (min(apply(m$C[R, , drop = FALSE], 2L, function(z) max(abs(z)))) == 0) return(NULL)
  x <- list(U = cbind(m$V[R, , drop = FALSE], s$y[R]), C = m$C, tot = colSums(m$C),
            R = R, w = rep(1, n), n = n, N = n, own = colnames(m$C), link = s$link,
            variance = "superpopulation", se = FALSE)
  f <- .fit_calib(x, control, reduce = "regression")
  if (f$converged) f
}

# Weights of eq. (3.2), or the reason why there are none.
.mr_weights <- function(p) {
  A <- vapply(p, `[[`, p[[1L]]$a1, "a1")
  m <- vapply(p, `[[`, 0, "mean")
  sc <- apply(A, 2L, stats::sd)
  if (all(sc > 0)) {
    f <- .el_inner(rep(1, nrow(A)), t((t(A) - m) / sc), numeric(ncol(A)), n0 = 0)
    w <- f$k / nrow(A)
    # without a solution the multipliers diverge and the weights vanish
    if (f$conv && abs(sum(w) - 1) < 1e-6) return(w)
  }
  k <- which(m <= apply(A, 2L, min) | m >= apply(A, 2L, max))
  if (!length(k)) {
    return(paste0("No positive weights of the respondents reproduce the means of all ",
                  "pairs together: ", paste(signif(m, 4), collapse = ", "), "."))
  }
  k <- k[1L]
  paste0("The mean ", signif(m[k], 4), " of pair ", k, " is outside the range of the ",
         "outcome model's predictions for respondents, ", signif(min(A[, k]), 4), " to ",
         signif(max(A[, k]), 4), ": the covariates predict the outcome too weakly or ",
         "the models are wrong.")
}

# The weights reproduce means of the outcome as modelled, so they are not used for
# other variables. Standard errors from a bootstrap of all steps. Samples without a
# solution are left out and counted.
.mean_multirobust <- function(fit, Z) {
  yn <- fit$input$y_name
  if (!identical(colnames(Z), yn)) {
    stop("method = \"multirobust\" estimates only the mean of the outcome as modelled, ",
         yn, ".", call. = FALSE)
  }
  s <- fit$s
  n <- length(s$R)
  est <- sum(fit$weights * Z) / n
  if (fit$B < 2L) return(list(est = est, se = NA_real_))
  start <- lapply(fit$models, `[[`, "response")
  rows <- c("V", "X", "C")
  b <- vapply(seq_len(fit$B), function(j) {
    i <- sample.int(n, replace = TRUE)
    b <- s
    b$R <- s$R[i]
    b$y <- s$y[i]
    b$pairs <- lapply(s$pairs, function(m) {
      v <- intersect(rows, names(m))
      m[v] <- lapply(m[v], function(M) M[i, , drop = FALSE])
      m
    })
    p <- suppressWarnings(.mr_pairs(b, fit$control, start))
    f <- if (is.character(p)) p else .mr_weights(p)
    if (is.character(f)) NA_real_ else sum(f * b$y[b$R])
  }, 0)
  bad <- sum(is.na(b))
  if (bad > 0) warning(bad, " of ", fit$B, " bootstrap samples had no solution.",
                       call. = FALSE)
  list(est = est, se = stats::sd(b, na.rm = TRUE))
}
