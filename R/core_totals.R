# Known and estimated totals ------------------------------------------------
#
# Internally: d$own, names of totals estimated from the sample itself; d$TV,
# covariance matrix of totals estimated from other sources (NULL if none);
# "(Intercept)" stands for N.

#' Population totals and their source
#'
#' Marks totals as known, as estimated from the sample, or as estimated from another survey, for
#' \code{totals} of \code{\link{method_calib}} and \code{\link{method_selection}}. The source matters
#' for the standard errors.
#'
#' @details
#' \code{totals} can be
#' \itemize{
#'   \item a named vector: known totals;
#'   \item \code{"sample"}: the weighted totals of the sample (the default of the methods), which need
#'     the covariates of nonrespondents;
#'   \item a survey design of another, independent survey that has the covariates: the totals, the
#'     population size and their covariance matrix are estimated from it;
#'   \item the result of \code{survey::svytotal()} for another survey, together with the population
#'     size;
#'   \item the result of \code{nmar_totals()};
#'   \item a list of these. If a total occurs twice, the first is used, for example
#'     \code{list(c("(Intercept)" = 38e6), other_survey)}.
#' }
#' For \code{\link{method_el}} the function describes means instead of totals:
#' \code{auxiliary_means = nmar_totals(means, vcov = )}.
#'
#' Totals of another survey have sampling errors. If they are given as known, the standard errors are
#' too small. As external totals they enter with their covariance matrix (Fuller, 1998; Opsomer and
#' Erciulescu, 2021).
#'
#' @param x Named vector of totals with the names of the model matrix. \code{"(Intercept)"} is the
#'   population size.
#' @param vcov Covariance matrix of external totals, or a vector of variances if they are
#'   uncorrelated.
#' @param from Source of the totals. With \code{vcov} the default is \code{"external"}.
#' @return Object of class \code{"nmar_totals"}.
#' @references
#' Fuller, W. A. (1998). Replication variance estimation for two-phase samples. Statistica Sinica,
#' 8(4), 1153--1164.
#'
#' Opsomer, J. D., and Erciulescu, A. L. (2021). Replication variance estimation after sample-based
#' calibration. Survey Methodology, 47(2), 265--277.
#' @examples
#' set.seed(1)
#' d <- data.frame(age = runif(1000, 25, 64), size = 1 + rpois(1000, 1.5))
#' d$y <- 7 + 0.03 * d$age - 0.1 * d$size + rnorm(1000, 0, 0.4)
#' d$y[runif(1000) > plogis(6.3 - 0.8 * d$y + 0.1 * d$size)] <- NA
#' known <- c("(Intercept)" = 1e5, size = 2.5e5)
#' age <- nmar_totals(c(age = 44.5e5), vcov = 20000^2)       # estimate with standard error 20000
#' nmar(y ~ age + size | size, d, method = method_calib(totals = list(known, age)))
#' @keywords engine
#' @export
nmar_totals <- function(x, vcov = NULL, from = c("known", "sample", "external")) {
  from <- if (missing(from) && !is.null(vcov)) "external" else match.arg(from)
  if (!is.numeric(x) || is.null(names(x)) || anyNA(x) || any(names(x) == "")) {
    stop("`x` must be a named numeric vector without NA.")
  }
  if ((from == "external") == is.null(vcov)) {
    stop("`vcov` is needed for external totals and only for these.")
  }
  if (!is.null(vcov)) {
    vcov <- as.matrix(vcov)
    if (ncol(vcov) == 1L && length(x) > 1L) vcov <- diag(drop(vcov))
    if (any(dim(vcov) != length(x))) stop("`vcov` does not match `x`.")
    if (!is.null(colnames(vcov)) && all(names(x) %in% colnames(vcov))) {
      vcov <- vcov[match(names(x), colnames(vcov)), match(names(x), colnames(vcov)),
                   drop = FALSE]
    }
    if (anyNA(vcov) || max(abs(vcov - t(vcov))) > 1e-8 * max(abs(vcov), 1e-300) ||
        any(diag(vcov) < 0)) stop("`vcov` is not a covariance matrix.")
    dimnames(vcov) <- list(names(x), names(x))
  }
  structure(list(total = x, vcov = vcov, from = from), class = "nmar_totals")
}

#' @exportS3Method
#' @noRd
print.nmar_totals <- function(x, digits = 5L, ...) {
  cat("Totals (", x$from, ")\n", sep = "")
  tab <- data.frame(total = signif(x$total, digits), row.names = make.unique(names(x$total)))
  if (!is.null(x$vcov)) tab$se <- signif(sqrt(diag(x$vcov)), digits)
  print(tab)
  invisible(x)
}

# Totals of the model-matrix columns in another survey. Terms with variables
# that the survey does not contain are left out.
.ext_totals <- function(x, forms, xlev) {
  s <- .read_design(x)
  M <- NULL
  for (f in forms) {
    lab <- attr(stats::terms(f), "term.labels")
    ok <- vapply(lab, function(l) all(all.vars(str2lang(l)) %in% names(s$data)), TRUE)
    f <- stats::reformulate(if (any(ok)) lab[ok] else "1")
    environment(f) <- environment(forms[[1L]])
    xl <- xlev[names(xlev) %in% rownames(attr(stats::terms(f), "factors"))]
    mf <- stats::model.frame(f, s$data, na.action = stats::na.pass, xlev = xl)
    Mj <- stats::model.matrix(f, mf)
    M <- cbind(M, Mj[, setdiff(colnames(Mj), colnames(M)), drop = FALSE])
  }
  bad <- colnames(M)[colSums(is.na(M)) > 0]
  if (length(bad)) {
    stop("Missing values in the other survey: ", paste(bad, collapse = ", "), ".",
         call. = FALSE)
  }
  q <- M * s$w
  nmar_totals(colSums(q), s$des$var(q), "external")
}

# Combine all forms of `pop_totals`. `mats`: model matrices of the sample.
.collect_totals <- function(x, forms, xlev, mats, w) {
  if (is.null(x)) return(NULL)
  one <- function(e) {
    if (inherits(e, "nmar_totals")) return(e)
    if (.is_design(e)) return(.ext_totals(e, forms, xlev))
    if (inherits(e, "svystat")) {
      return(nmar_totals(stats::coef(e), stats::vcov(e), "external"))
    }
    if (is.character(e) && identical(unname(e), "sample")) return("sample")
    if (is.numeric(e)) {
      if (is.null(names(e))) stop("`totals` must be named.", call. = FALSE)
      if (any(bad <- !is.finite(e))) {
        stop("`totals` must be finite: ", paste(names(e)[bad], collapse = ", "), ".",
             call. = FALSE)
      }
      first <- e[match(names(e), names(e))]
      if (any(abs(e - first) > 1e-8 * pmax(abs(first), 1))) {
        stop("`totals` contains different totals under the same name.",
             call. = FALSE)
      }
      return(nmar_totals(e[!duplicated(names(e))]))
    }
    stop("`totals` must be a named vector, \"sample\", a survey design object, ",
         "a svytotal() result or a list of these.", call. = FALSE)
  }
  plain <- !inherits(x, c("nmar_totals", "svystat")) && !.is_design(x) && is.list(x)
  parts <- lapply(if (plain) unname(x) else list(x), one)
  tot <- numeric(0)
  own <- character(0)
  V <- NULL
  for (p in parts) {
    if (identical(p, "sample")) {
      M <- mats[, !duplicated(colnames(mats)), drop = FALSE]
      M <- M[, setdiff(colnames(M), names(tot)), drop = FALSE]
      if (anyNA(w)) stop("Totals of the sample need the weights of all units.",
                         call. = FALSE)
      miss <- colSums(is.na(M)) > 0
      if (any(miss)) {
        message("Not observed for all sampled units, no total from the sample: ",
                paste(colnames(M)[miss], collapse = ", "), ".")
      }
      M <- M[, !miss, drop = FALSE]
      tot <- c(tot, colSums(M * w))
      own <- c(own, colnames(M))
      next
    }
    names(p$total) <- .match_terms(names(p$total), colnames(mats))
    i <- !names(p$total) %in% names(tot) & !duplicated(names(p$total))
    nm <- names(p$total)[i]
    tot <- c(tot, p$total[i])
    if (p$from == "sample") own <- c(own, nm)
    if (p$from == "external" && length(nm)) {
      k <- NROW(V)
      Vn <- matrix(0, k + length(nm), k + length(nm),
                   dimnames = rep(list(c(rownames(V), nm)), 2L))
      if (k) Vn[seq_len(k), seq_len(k)] <- V
      Vn[k + seq_along(nm), k + seq_along(nm)] <- p$vcov[i, i]
      V <- Vn
    }
  }
  list(tot = tot, own = own, V = V)
}

# N, the total of the intercept, divides everything.
.check_size <- function(N) {
  if (!isTRUE(N > 0)) {
    stop("The population size in `totals` must be positive; it is ", format(N), ".",
         call. = FALSE)
  }
  N
}

.is_own <- function(d, nm) nm %in% d$own

# Covariance matrix of (N, totals `nm`) from other sources; NULL if zero.
.tv <- function(d, nm) {
  if (is.null(d$TV)) return(NULL)
  nm <- c("(Intercept)", nm)
  V <- matrix(0, length(nm), length(nm))
  i <- which(nm %in% rownames(d$TV))
  if (!length(i)) return(NULL)
  V[i, i] <- d$TV[nm[i], nm[i]]
  if (any(V != 0)) V else NULL
}

# Names of the totals behind the calibration equations.
.cal_names <- function(d) {
  if (d$method == "chang_kott") d$c_names else c(colnames(d$V), d$xt_names)
}

# Part of the calibration variables whose totals come from the sample.
.cal_own <- function(xi, d, X = d$X, V = d$V, C = d$Cmat) {
  own <- .is_own(d, .cal_names(d))
  if (!any(own)) return(NULL)
  if (d$method == "chang_kott") {
    if (is.null(C)) return(NULL)
    C[, !own] <- 0
    return(C)
  }
  V[, !own[seq_len(d$Q)]] <- 0
  j <- own[-seq_len(d$Q)]
  b <- .split(xi, d)$beta[d$xt_idx][j]
  cbind(V, drop(X[, d$xt_idx[j], drop = FALSE] %*% b))
}

# The same for nonrespondents; NULL if their covariates are not observed.
.cal_own0 <- function(xi, d, nr) {
  if (!nr$n) return(NULL)
  C <- .cal_own(xi, d, nr$X, nr$V, nr$Co)
  if (anyNA(C)) NULL else C
}

# With u = 1 variances refer to the finite population of size sum(w); u = 0
# ignores the sampling fraction (with-replacement sampling, or a population that
# is much larger than the sum of the weights).
.u <- function(d) if (is.null(d$u)) 1 else d$u
.bfac <- function(w, d) if (.u(d) == 0) rep(1, length(w)) else pmax(1 - 1 / w, 0)

# Two-phase variance of sum over the sample of contributions a_i U_i - w_i Uo_i
# (Uo: part offset by totals of the sample) minus population totals of U - Uo.
.two_phase <- function(U, Uo, a, w, u) {
  if (is.null(Uo)) return(crossprod(U * pmax(a * (a - u), 0), U))
  Uk <- U - Uo
  crossprod(U * pmax(a * (a - w), 0), U) + crossprod(Uk * pmax(a * (w - u), 0), Uk)
}
