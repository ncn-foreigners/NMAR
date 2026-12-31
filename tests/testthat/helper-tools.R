# Data and fits for test-tools-*.R: the functions ps_*() with results of nmar().
# ps_nmar() is the reference; its numbers are tested against the original package in
# test-core-reference.R.
quiet <- function(e) suppressWarnings(suppressMessages(e))

tools_data <- function() {
  s <- sim_ps(n = 1500, gy = -0.8, seed = 3)
  d <- s$data
  d$w <- rep(c(1.5, 2, 3), length.out = nrow(d))
  d$st <- rep(1:5, length.out = nrow(d))
  d$psu <- rep(seq_len(nrow(d) / 5), each = 5)
  d
}
tools_design <- function(d) {
  survey::svydesign(ids = ~psu, strata = ~st, weights = ~w, data = d, nest = TRUE)
}
tools_totals <- function(d) {
  colSums(model.matrix(~ gender + age + earners + hhsize + distB, d) * d$w)
}
f_tools <- ly ~ gender + age + earners + hhsize + distB | gender + hhsize + distB

tools_engines <- function() list(
  calib = method_calib(), regression = method_calib(reduce = "regression"),
  probit = method_calib(link = "probit"), el = method_el(variance_method = "linearization"),
  exptilt = method_exptilt(), riddles = method_exptilt(score = "riddles"),
  selection = method_selection(estimator = "calibration"),
  imputation = method_selection(estimator = "calibration", imputation = TRUE))
tools_fits <- function(d) lapply(tools_engines(), function(e) quiet(nmar(f_tools, d, e)))

# The same models with ps_nmar()
tools_ps <- function(d, ...) {
  quiet(ns("ps_nmar")(f_out, f_resp, d, "sample", sampling = "wr", ...))
}
as_ps <- function(x) ns(".as_ps")(x, "test", ns(".tool_engines")$all)
