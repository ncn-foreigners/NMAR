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

.method_selection <- function() {
  list(label = "selection model", needs = "outcome", fit = .fit_selection,
       mean = .mean_selection)
}

# informative: weight the outcome model (sampling depends on y given covariates)
# imputation:  mean of the modelled outcome with the imputation term
.fit_selection <- function(x, control, estimator = "calibration",
                           informative = FALSE, imputation = TRUE) {
  estimator <- match.arg(estimator)
  o <- .sel_design(x, control, informative)
  f <- .sel_calibration(x, o$d, o$nr, control)
  f$estimator <- estimator
  if (f$converged) {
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
  list(d = d, nr = nr, fam = fam)
}

# Positions of the response coefficients (gamma_v, gamma_y) in the order of the
# formula: the outcome is the only column of U that is not in V.
.sel_order <- function(x) {
  match(x$u_names, c(colnames(x$V), setdiff(x$u_names, colnames(x$V))))
}

.sel_calibration <- function(x, d, nr, control) {
  if (is.null(x$C)) {
    stop("estimator = \"calibration\" needs `calib`.", call. = FALSE)
  }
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
  p <- .finish_fit(list(d = d, nr = nr,
                        names = list(xi = nm, X = colnames(d$X), V = vn),
                        ynm = x$y_name, imputation = "mean", M = 1L, design = x$des,
                        sampling = "fixed"), s)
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
  if (!is.null(fit$parts)) for (j in which(!own)) {
    d <- fit$d
    e <- Z[, j] - est[j]
    d$g <- function(y) e
    r <- .row_Y1(fit$xi, d, fit$nr, a)
    se[j] <- sqrt(max(.row_var(fit$parts, r, d, fit$nr, fit$input$des), 0)) / sum(a)
  }
  list(est = est, se = se, type = ifelse(own, k, "Y1"))
}
