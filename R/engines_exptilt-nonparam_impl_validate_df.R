# X and Z define the cells, Y has the counts for each value of the outcome.
et_np_validate_df <- function(X, Y, Z, refuse_col) {
  if (!is.character(refuse_col) || length(refuse_col) != 1L || is.na(refuse_col) ||
      refuse_col == "") {
    stop("`refusal_col` must be the name of one column.", call. = FALSE)
  }
  all_names <- c(colnames(X), colnames(Y), colnames(Z), refuse_col)
  twice <- unique(all_names[duplicated(all_names)])
  if (length(twice)) {
    stop("A column can be used only once: ", paste(twice, collapse = ", "), ".", call. = FALSE)
  }
  nmar_refuse_columns(list(X, Y, Z), anyNA, "Missing values in: ")
  nmar_refuse_columns(list(Y), function(v) !is.numeric(v), "Counts must be numeric: ")
  nmar_refuse_columns(list(Y), function(v) any(is.infinite(v)), "Infinite values in: ")
  invisible(TRUE)
}
