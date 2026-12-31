# Names of the interface before version 0.7.0 -------------------------------

#' Old names of the methods
#'
#' Since version 0.7.0 methods are chosen with \code{nmar(method = )}, and their functions
#' are called \code{method_*()}. The old names give the same results, with a warning that
#' shows the new name. They will be removed in a later version.
#'
#' \tabular{ll}{
#' Old \tab New \cr
#' \code{nmar(..., engine = calib_engine())} \tab \code{nmar(..., method = "calib")} or
#' \code{nmar(..., method = method_calib())} \cr
#' \code{calib_engine()} \tab \code{\link{method_calib}} \cr
#' \code{el_engine()} \tab \code{\link{method_el}} \cr
#' \code{tilt_engine()} \tab \code{\link{method_tilt}} \cr
#' \code{semiparametric_engine()} \tab \code{\link{method_semiparametric}} \cr
#' \code{selection_engine()} \tab \code{\link{method_selection}} \cr
#' \code{categorical_engine()} \tab \code{\link{method_categorical}} \cr
#' \code{mbc_engine()} \tab \code{\link{method_mbc}} \cr
#' \code{multirobust_engine()} \tab \code{\link{method_multirobust}} \cr
#' \code{induced_logit_engine()} \tab \code{\link{method_induced_logit}} \cr
#' \code{exptilt_engine()} \tab \code{\link{method_exptilt}} \cr
#' \code{exptilt_nonparam_engine()} \tab \code{\link{method_exptilt_nonparam}}
#' }
#'
#' @param ... Arguments of the new function.
#' @return The result of the new function.
#' @name nmar-deprecated
#' @keywords internal
NULL

.old_name <- function(name, ...) {
  new <- paste0("method_", name)
  .Deprecated(msg = paste0(name, "_engine() is now ", new, "(). Use nmar(..., method = ",
                           if (name %in% .methods_plain) paste0("\"", name, "\")") else
                             paste0(new, "(...))"), "."))
  get(new, envir = environment(.old_name), mode = "function")(...)
}

#' @rdname nmar-deprecated
#' @export
calib_engine <- function(...) .old_name("calib", ...)

#' @rdname nmar-deprecated
#' @export
el_engine <- function(...) .old_name("el", ...)

#' @rdname nmar-deprecated
#' @export
tilt_engine <- function(...) .old_name("tilt", ...)

#' @rdname nmar-deprecated
#' @export
semiparametric_engine <- function(...) .old_name("semiparametric", ...)

#' @rdname nmar-deprecated
#' @export
selection_engine <- function(...) .old_name("selection", ...)

#' @rdname nmar-deprecated
#' @export
categorical_engine <- function(...) .old_name("categorical", ...)

#' @rdname nmar-deprecated
#' @export
mbc_engine <- function(...) .old_name("mbc", ...)

#' @rdname nmar-deprecated
#' @export
multirobust_engine <- function(...) .old_name("multirobust", ...)

#' @rdname nmar-deprecated
#' @export
induced_logit_engine <- function(...) .old_name("induced_logit", ...)

#' @rdname nmar-deprecated
#' @export
exptilt_engine <- function(...) .old_name("exptilt", ...)

#' @rdname nmar-deprecated
#' @export
exptilt_nonparam_engine <- function(...) .old_name("exptilt_nonparam", ...)
