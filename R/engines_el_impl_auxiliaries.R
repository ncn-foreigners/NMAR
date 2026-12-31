#' Auxiliary design computation
#'
#' Computes the respondent-side auxiliary matrix and the population means vector
#' used for centering \eqn{X - \mu_x}. When \code{auxiliary_means} is supplied, only
#' respondent rows are required to be fully observed. NA values are permitted on
#' nonrespondent rows. When \code{auxiliary_means} is \code{NULL}, auxiliaries must be fully
#' observed in the full data used to estimate population means.
#'
#' @keywords internal
el_resolve_auxiliaries <- function(aux_design_full,
                                   respondent_mask,
                                   auxiliary_means,
                                   weights_full = NULL) {
  n_resp <- if (!is.null(respondent_mask)) sum(respondent_mask) else 0
  if (is.null(aux_design_full) || !is.matrix(aux_design_full) || ncol(aux_design_full) == 0) {
    return(list(
      auxiliary_design = matrix(nrow = n_resp, ncol = 0),
      means = NULL
    ))
  }

  aux_resp <- aux_design_full[respondent_mask, , drop = FALSE]

  if (!is.null(auxiliary_means)) {
    names(auxiliary_means) <- .match_terms(names(auxiliary_means), colnames(aux_resp))
    provided_names <- names(auxiliary_means)
    missing_names <- setdiff(colnames(aux_resp), provided_names)
    if (length(missing_names) > 0) {
      stop(
        sprintf(
          "auxiliary_means must supply entries for: %s",
          paste(missing_names, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    extra <- setdiff(provided_names, colnames(aux_resp))
    if (length(extra) > 0 && is.null(attr(auxiliary_means, "vcov"))) {
      warning(
        sprintf(
          "Ignoring unused names in 'auxiliary_means': %s",
          paste(extra, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    ordered_means <- auxiliary_means[colnames(aux_resp)]
    mu <- as.numeric(ordered_means)
    names(mu) <- colnames(aux_resp)
    return(list(auxiliary_design = aux_resp, means = mu))
  }

  el_validate_matrix(
    aux_design_full,
    allow_na = FALSE,
    label = "Auxiliary variables",
    severity = "error",
    row_map = NULL,
    scope_note = " in full data (needed to compute population means)",
    plural_label = TRUE
  )

  if (!is.null(weights_full)) {
    mu <- as.numeric(colSums(aux_design_full * weights_full) / sum(weights_full))
  } else {
    mu <- as.numeric(colMeans(aux_design_full))
  }
  names(mu) <- colnames(aux_resp)
  list(auxiliary_design = aux_resp, means = mu)
}

#' Strata augmentation for survey designs
#'
#' Augments the auxiliary design with strata dummies and appends stratum-share
#' means when user-supplied \code{auxiliary_means} are present. Dummies already in
#' the span of the auxiliaries and the intercept, such as a stratum that also
#' stands in the formula, are left out. Shares refer to the sum of
#' \code{weights_full}, so the weights must cover nonrespondents too.
#'
#' @keywords internal
el_augment_strata_aux <- function(aux_design_full,
                                  strata_factor,
                                  weights_full,
                                  auxiliary_means) {
  if (is.null(aux_design_full) || !is.matrix(aux_design_full)) {
    return(list(mat = aux_design_full, means = auxiliary_means))
  }
  if (is.null(strata_factor) || length(unique(strata_factor)) <= 1L) {
    return(list(mat = aux_design_full, means = auxiliary_means))
  }
  if (nrow(aux_design_full) != length(strata_factor)) {
    stop("Strata factor must align with auxiliary design rows.", call. = FALSE)
  }
  strata_levels <- levels(strata_factor)
  if (length(strata_levels) <= 1L) {
    return(list(mat = aux_design_full, means = auxiliary_means))
  }
  dummy_levels <- strata_levels[-1L]
  strata_mat <- stats::model.matrix(~strata_factor)[, -1, drop = FALSE]
  colnames(strata_mat) <- paste0("strata_", dummy_levels)

  complete <- stats::complete.cases(aux_design_full)
  keep <- nmar_independent_columns(cbind(1, aux_design_full, strata_mat)[complete, , drop = FALSE])
  keep <- keep[keep > 1L + ncol(aux_design_full)] - 1L - ncol(aux_design_full)
  strata_mat <- strata_mat[, keep, drop = FALSE]
  dummy_levels <- dummy_levels[keep]
  mat_aug <- cbind(aux_design_full, strata_mat)

  means_aug <- auxiliary_means
  if (!is.null(weights_full) && !is.null(means_aug)) {
    W_h <- vapply(strata_levels, function(lev) sum(weights_full[strata_factor == lev]), numeric(1))
    strata_means <- (W_h / sum(weights_full))[dummy_levels]
    names(strata_means) <- colnames(strata_mat)
    means_aug <- structure(c(means_aug, strata_means), vcov = attr(auxiliary_means, "vcov"))
  }

  list(mat = mat_aug, means = means_aug)
}
