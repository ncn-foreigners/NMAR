# Survey designs -----------------------------------------------------------
#
# Every design-based variance in the package is the variance of the total of
# linearised contributions z_i (rows of the sample). `des` therefore only has to
# supply
#   var(q)  variance matrix of the column totals of q,
#   miss    1 - S_ii for var(q) = q'S q; NULL if zero for all units,
#   df      degrees of freedom.
# If var(.) is unbiased under the sampling design for fixed z, then with response
# as a second phase, independent between units,
#   E_R(z'S z) = E_R(z)'S E_R(z) + sum_i S_ii Var_R(z_i),
# while the two-phase variance contains sum_i Var_R(z_i). The missing part,
# sum_i (1 - S_ii) Var_R(z_i), is estimated from the respondents by
#   sum_R miss_i (1 - p_i) D_i D_i',   D_i = z_i(R = 1) - z_i(R = 0).
# It vanishes for with-replacement variance estimators (S_ii = 1).

.is_design <- function(x) {
  inherits(x, c("survey.design", "svyrep.design", "twophase", "twophase2",
                "svyimputationList"))
}

.des_df <- function(des) if (is.null(des)) Inf else des$df

# Data, sampling weights and `des` from an object of the survey package.
.read_design <- function(x) {
  if (!requireNamespace("survey", quietly = TRUE)) {
    stop("Survey design objects need the package survey.", call. = FALSE)
  }
  if (inherits(x, c("twophase", "twophase2"))) {
    stop("Two-phase designs are not supported: response is the second phase ",
         "here. Use the design of the first phase.", call. = FALSE)
  }
  if (inherits(x, "svyimputationList")) {
    stop("Fit each imputed data set separately.", call. = FALSE)
  }
  if (inherits(x, c("DBIsvydesign", "DBIrepdesign"))) {
    stop("Database-backed designs are not supported; load the variables first.",
         call. = FALSE)
  }
  rep <- inherits(x, "svyrep.design")
  data <- as.data.frame(x$variables)
  w <- as.numeric(stats::weights(x, "sampling"))
  if (nrow(data) != length(w)) {
    stop("The design object has ", length(w), " weights for ", nrow(data),
         " rows of data.", call. = FALSE)
  }
  if (any(w < 0, na.rm = TRUE)) {
    stop("The design has negative weights (", sum(w < 0, na.rm = TRUE), " units). Weights ",
         "from linear calibration can be negative; use calfun = \"raking\" or bounds in ",
         "survey::calibrate().", call. = FALSE)
  }
  keep <- which(is.finite(w) & w > 0)            # zero weights: units outside a domain
  if (!length(keep)) stop("All sampling weights are zero.", call. = FALSE)
  des <- if (rep) .des_rep(x, w, keep) else .des_svy(x, w, keep)
  des$object <- x
  des$keep <- keep
  des$n_all <- length(w)
  list(data = data[keep, , drop = FALSE], w = w[keep], des = des)
}

.des_svy <- function(x, w, keep) {
  n <- length(w)
  var <- function(q) {
    q <- as.matrix(q)
    z <- matrix(0, n, ncol(q))
    z[keep, ] <- q / w[keep]
    unname(matrix(stats::vcov(survey::svytotal(z, x)), ncol(q)))
  }
  if (inherits(x, "pps")) {
    D <- x$dcheck
    miss <- if (length(D) == 1L) {
      M <- as.matrix(D[[1L]]$dcheck)
      s <- if (identical(x$variance, "YG")) diag(M) - rowSums(M) else diag(M)
      1 - s[if (is.null(D[[1L]]$id)) seq_len(n) else as.integer(D[[1L]]$id)]
    } else rep(0, n)
    clus <- NULL
  } else {
    f <- x$fpc
    miss <- if (is.null(f$popsize)) rep(0, n) else {
      r <- as.matrix(f$sampsize)[, seq_len(NCOL(f$popsize)), drop = FALSE] /
        as.matrix(f$popsize)
      if (NCOL(f$popsize) < NCOL(x$cluster)) rep(0, n) else
        apply(r, 1L, prod)
    }
    clus <- x$cluster
  }
  k <- if (is.null(clus)) NA_integer_ else length(unique(clus[keep, 1L]))
  h <- if (is.null(x$strata)) NA_integer_ else
    length(unique(as.data.frame(x$strata)[keep, 1L]))
  miss <- unname(miss[keep])
  fast <- tryCatch(.fast_var(x, w, keep), error = function(e) NULL)
  if (!is.null(fast)) {                          # used only if identical
    q <- cbind(seq_along(keep) %% 7, cos(seq_along(keep))) * w[keep]
    a <- var(q)
    if (isTRUE(max(abs(fast(q) - a)) <= 1e-9 * max(abs(a)))) var <- fast
  }
  .des_check(list(var = var, miss = if (any(abs(miss) > 1e-10)) miss,
       df = survey::degf(x), n_psu = k, n_strata = h,
       clustered = isTRUE(k < length(keep)),
       label = paste0("survey design object (", if (is.na(k)) "pps" else
         paste0(k, " PSUs, ", h, " strat", if (h == 1L) "um" else "a"),
         if (any(miss > 1e-10)) ", finite population correction", ")")))
}

# Vectorised version of the stratified multistage variance of
# survey::svyrecvar() for designs without post-stratification: the sum over
# stages s of prod_{l < s} f_l (1 - f_s) n / (n - 1) times the within-stratum sum
# of squares of the cluster totals.
.fast_var <- function(x, w, keep) {
  if (!is.null(x$postStrata) || inherits(x, "pps") || isTRUE(x$pps) ||
      length(keep) < length(w)) return(NULL)
  ns <- as.matrix(x$fpc$sampsize)
  Ns <- x$fpc$popsize
  if (!is.null(Ns)) Ns <- as.matrix(Ns)
  S <- if (is.null(Ns)) 1L else ncol(x$cluster)
  n <- length(w)
  up <- rep(1L, n)
  carry <- rep(1, n)
  parts <- list()
  for (s in seq_len(S)) {
    h <- as.integer(factor(paste(up, as.character(x$strata[, s]))))
    g <- as.integer(factor(paste(h, as.character(x$cluster[, s]))))
    i <- which(!duplicated(g))[order(g[!duplicated(g)])]
    f <- if (is.null(Ns) || s > ncol(Ns)) rep(0, n) else ns[, s] / Ns[, s]
    m <- ns[i, s]
    c0 <- carry[i] * (1 - f[i]) * ifelse(m > 1, m / (m - 1), 0)
    if (any(m < 2 & f[i] < 1)) return(NULL)
    parts[[s]] <- list(g = g, h = h[i], m = m, r = sqrt(c0))
    carry <- carry * f
    up <- g
    if (all(carry == 0)) break
  }
  function(q) {
    q <- as.matrix(q)
    V <- matrix(0, ncol(q), ncol(q))
    for (p in parts) {
      t <- rowsum(q, p$g)
      e <- (t - rowsum(t, p$h)[p$h, , drop = FALSE] / p$m) * p$r
      V <- V + crossprod(e)
    }
    unname(V)
  }
}

.des_rep <- function(x, w, keep) {
  F <- as.matrix(stats::weights(x, "analysis"))[keep, , drop = FALSE] / w[keep]
  F <- unname(F)
  sc <- as.numeric(x$scale)
  rs <- as.numeric(x$rscales)
  if (length(sc) != 1L || !is.finite(sc) || !length(rs) %in% c(1L, ncol(F)) ||
      any(!is.finite(rs))) {
    stop("The replicate design has no valid `scale` and `rscales`.", call. = FALSE)
  }
  if (length(rs) == 1L) rs <- rep(rs, ncol(F))
  mse <- isTRUE(x$mse)
  use <- rs > 0
  var <- function(q) {
    q <- as.matrix(q)
    th <- crossprod(F, q)
    m <- if (mse) colSums(q) else colMeans(th[use, , drop = FALSE])
    e <- sweep(th, 2L, m)
    unname(sc * crossprod(e * rs, e))
  }
  m <- if (mse) 1 else rowMeans(F[, use, drop = FALSE])
  miss <- 1 - sc * drop((F - m)^2 %*% rs)
  .des_check(list(var = var, miss = if (any(abs(miss) > 1e-8)) miss,
       df = survey::degf(x), n_psu = NA_integer_, n_strata = NA_integer_,
       clustered = TRUE, F = F, scale = sc, rscales = rs, mse = mse,
       label = paste0(ncol(F), " replicate weights (", x$type, ")")))
}

.des_check <- function(des) {
  if (!isTRUE(des$df >= 1)) {
    stop("The design leaves no degrees of freedom for variance estimation.",
         call. = FALSE)
  }
  des
}

# First-stage strata and PSUs given as vectors: with-replacement sampling.
.des_psu <- function(st, cu, n) {
  if (is.null(st)) st <- rep(1L, n)
  if (is.null(cu)) cu <- seq_len(n)
  if (anyNA(st) || anyNA(cu)) stop("`strata` and `cluster` must not contain NA.",
                                   call. = FALSE)
  psu <- as.character(interaction(st, cu, drop = TRUE, lex.order = TRUE))
  id <- !duplicated(psu)
  des <- list(psu = psu, psu_id = psu[id], strat_of_psu = as.character(st)[id],
              n_psu = sum(id), n_strata = length(unique(st)))
  lone <- sum(table(des$strat_of_psu) == 1L)
  if (lone) warning(lone, " stratum/strata with a single PSU: centred at the ",
                    "overall mean of the PSU totals.", call. = FALSE)
  des$df <- des$n_psu - des$n_strata
  if (des$df < 1L) stop("Too few PSUs for variance estimation.", call. = FALSE)
  des$clustered <- des$n_psu < n
  des$label <- paste0("between-PSU (", des$n_psu, " PSUs, ", des$n_strata,
                      " strata)")
  des$var <- function(q) .psu_var(q, des)
  des
}

# Variance of the column totals of q (rows in the order of the full sample)
# under stratified with-replacement sampling of PSUs.
.psu_var <- function(q, des) {
  q <- as.matrix(q)
  tot <- rowsum(q, des$psu, reorder = FALSE)
  h <- des$strat_of_psu[match(rownames(tot), des$psu_id)]
  V <- matrix(0, ncol(q), ncol(q))
  grand <- colMeans(tot)
  for (s in unique(h)) {
    t1 <- tot[h == s, , drop = FALSE]
    nh <- nrow(t1)
    e <- if (nh > 1L) sweep(t1, 2L, colMeans(t1)) else sweep(t1, 2L, grand)
    V <- V + crossprod(e) * (if (nh > 1L) nh / (nh - 1) else 1)
  }
  V
}

# Put respondents' and nonrespondents' contributions in data order.
.full_rows <- function(qR, qRc, d, nr) {
  qR <- as.matrix(qR)
  out <- matrix(0, nrow(qR) + nr$n, ncol(qR))
  out[d$rows, ] <- qR
  if (!is.null(qRc) && nr$n) out[nr$rows, ] <- as.matrix(qRc)
  out
}

# Design-based variance of the totals of contributions qR (respondents) and qRc
# (nonrespondents), including the missing part of the response variance. qD: the
# differences D_i for respondents; p: their response probabilities.
.des_var <- function(qR, qRc, qD, p, d, nr, des) {
  V <- des$var(.full_rows(qR, qRc, d, nr))
  if (is.null(des$miss) || is.null(qD)) return(V)
  qD <- as.matrix(qD)
  V + unname(crossprod(qD * (des$miss[d$rows] * (1 - p)), qD))
}
