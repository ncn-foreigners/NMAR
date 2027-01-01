# Developing a New NMAR Estimator

This guide is for developers of the package. It describes the code of
version 0.7.

## What happens in a call

`nmar(y ~ x1 | x2, data, method = method_calib())`

1.  [`method_calib()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_calib.md)
    checks the options and returns an object with the classes
    `nmar_engine_calib`, `nmar_engine_method` and `nmar_engine`.
    `method = "calib"` makes the same object with the defaults.
2.  [`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
    checks the data, creates a survey design if `weights` is given,
    repeats rows for `counts`, and removes the outcome from the right
    side of `|`. Then it calls `run_engine()`.
3.  `run_engine.nmar_engine_method()` turns the formula `y ~ a | b` into
    separate formulas for the response model, the calibration variables
    and the outcome model, and calls `nmar_fit()`.
4.  `nmar_fit()` builds the model matrices and totals and calls the
    function of the method, here `.method_calib()`.
5.  The estimates go to
    [`new_nmar_result()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/new_nmar_result.md),
    which gives an object of class `nmar_result`.

A new method needs its own code only in steps 1 and 4.

| File | Content |
|----|----|
| `R/nmar.R` | [`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md), names of the methods, weights and counts |
| `R/engines_methods.R` | functions `method_*()` with help pages, formulas, `run_engine()`, printing |
| `R/fit.R` | `nmar_fit()`: model matrices, totals, checks of the data |
| `R/method_<name>.R` | equations of one method |
| `R/core_*.R` | shared code: links, families, solver, variances, survey designs, totals |
| `R/engines_tools.R` | results as input of the tools [`nmar_diagnostics()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md), [`nmar_weak_ci()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_weak_ci.md) and others |
| `R/S3_nmar_result_*.R` | result object and its S3 methods |

[`method_el()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_el.md)
and
[`method_induced_logit()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_induced_logit.md)
are older and have their own `run_engine()` methods in
`R/engines_el_*.R` and `R/engines_induced_logit_*.R`, with shared code
in `R/shared_*.R`. Do not use this structure for new methods.

## The function of a method

`.method_<name>()` has no arguments and returns a list:

- `label`: name for the output.
- `needs`: `"calib"`, `"outcome"` or both, the formulas that the method
  cannot do without.
- `fit`: `function(x, control, ...)`, which estimates the response
  model. `...` are the options of the method.
- `mean`: `function(fit, Z)`, which returns `list(est, se)` for the
  means of the columns of `Z`, a matrix with one row for each
  respondent.

`x` contains among others

| Element | Meaning |
|----|----|
| `data`, `R`, `w`, `n`, `N` | data, response indicator, weights, sample size, population size |
| `U`, `u_names` | matrix of the response model for respondents, with the outcome, and its names |
| `C`, `tot` | calibration variables of all units and their totals |
| `X`, `y` | matrix of the outcome model for all units, outcome of respondents |
| `V` | columns of the response model without the outcome, for all units |
| `link`, `family` | functions of the link and family of the outcome |
| `des`, `variance` | survey design or `NULL`; `"design"`, `"finite"` or `"superpopulation"` |

`fit()` returns a list with at least

- `coefficients`: response model, with the names `x$u_names`,
- `converged`: `TRUE` or `FALSE`. Without a solution `nmar_fit()` sets
  the estimates to `NA` and gives a warning,
- `weights`: for respondents, the weight divided by the response
  probability,
- `vcov`: covariance matrix of the coefficients.

Optional elements are `iterations` and `roots` (several solutions), and
everything that [`mean()`](https://rdrr.io/r/base/mean.html) needs.

## Example

Exact calibration: with as many totals as coefficients the response
model solves \sum\_{R_i = 1} w_i c_i / p_i = T. This is a special case
of
[`method_calib()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_calib.md),
which makes the result easy to check.

`R/method_exact.R`:

``` r

# Exact calibration: as many totals as response coefficients.
.method_exact <- function() {
  list(label = "exact calibration", needs = "calib", fit = .fit_exact, mean = .mean_calib)
}

.fit_exact <- function(x, control) {
  if (ncol(x$C) != ncol(x$U)) {
    stop("method_exact() needs as many totals as response coefficients.", call. = FALSE)
  }
  o <- .calib_design(x)                     # input of the functions in core_*.R
  rate <- sum(x$w[x$R]) / x$N
  s <- .newton(
    fn = function(g) .h_cal(g, o$d),        # sum of w c / p minus the totals
    jac = function(g) .h_jac_gamma(g, o$d),
    x0 = c(x$link$linkfun(rate), numeric(ncol(x$U) - 1L)),
    scale = abs(x$tot) + x$N, tol = control$tol, maxit = control$maxit
  )
  .calib_result(list(xi = s$par, converged = s$conv, iterations = s$iter), o$d, o$nr, x)
}
```

`.newton()` is the solver of the package. `.calib_result()` adds the
weights and the covariance matrix, which includes the survey design and
the estimation of the totals. `.mean_calib()` gives the weighted mean
and its standard error.

The options, in `R/engines_methods.R`, with a help page:

``` r

#' Exact calibration
#'
#' ...
#' @inheritParams method_calib
#' @return An object for the argument \code{method} of \code{\link{nmar}}.
#' @keywords engine
#' @export
method_exact <- function(link = c("logit", "probit", "cloglog"), totals = NULL,
                         variance = NULL, control = list()) {
  .method_engine("exact",
                 args = list(link = match.arg(link), totals = totals, variance = variance),
                 options = list(), control = control)
}
```

`args` are arguments of `nmar_fit()`, `options` are passed to `fit()`.
`@keywords engine` puts the help page on the website under “Methods”.

## Where a method is registered

| File | Object | What to add |
|----|----|----|
| `R/nmar.R` | `.methods_plain` | the name at the end, if the method works without options; otherwise `.methods_options` with an example of the options |
| `R/engines_methods.R` | `.method_formulas()` | does the method use calibration variables (`out$calib`) and an outcome model (`out$outcome`)? |
| `R/engines_methods.R` | `engine_name.nmar_engine_method()` | identifier, here `"exact_calibration"` |
| `R/engines_methods.R` | `.method_label()` | text for options that should stand in the output |
| `R/S3_nmar_engine_methods.R` | `s3_engine_label()`, `.method_of_label()` | title and name for the identifier |
| `R/engines_tools.R` | `.engine_label()` | name for error messages of the tools |
| `R/engines_tools.R` | `.tool_engines`, `.as_ps()` | only if the tools can use the method |

For the example the changes of `.method_formulas()` are

``` r

if (m %in% c("calib", "exact") || identical(engine$options$estimator, "calibration")) {
  out$calib <- f(NULL, both)
}
if (!m %in% c("calib", "exact")) out$outcome <- f(y, if (heck) la else both)
```

Methods that take lists of models,
[`method_multibc()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_multibc.md)
and
[`method_multirobust()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_multirobust.md),
use `.list_formulas()`. Methods in `.boot_methods` have bootstrap
standard errors, do not accept weights or designs, and have no response
probabilities in
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html).

## The result

Every result comes from
[`new_nmar_result()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/new_nmar_result.md).
[`validate_nmar_result()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/validate_nmar_result.md)
checks it and fills in missing parts, so
[`summary()`](https://rdrr.io/r/base/summary.html),
[`confint()`](https://rdrr.io/r/stats/confint.html),
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`weights()`](https://rdrr.io/r/stats/weights.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html), `tidy()` and
`glance()` work for every method. For methods of `nmar_fit()` the object
is made by `run_engine.nmar_engine_method()`.

| Element | Content |
|----|----|
| `y_hat`, `se`, `estimate_name` | estimate, standard error, name of the outcome. For categorical outcomes one value for each category, with the covariance matrix in `estimate_vcov` |
| `converged` | was a solution found? |
| `model` | `coefficients` of the response model and their covariance matrix `vcov`. `vcov(result)` is the variance of the estimate |
| `weights_info` | `values`: weights of respondents before scaling; `trimmed_fraction` |
| `sample` | `n_total` (population size), `n_respondents`, `is_survey`, `design` |
| `inference` | `variance_method`, `df` (degrees of freedom of a survey design, otherwise `NA`), `message` |
| `diagnostics` | results of the method, for example `test`, `roots`, `instruments` |
| `meta` | `engine_name`, `call`, `formula` |
| `extra` | other objects, for example `fit`, the result of `nmar_fit()` |

- [`weights()`](https://rdrr.io/r/stats/weights.html) scales
  `weights_info$values` to the sum 1, or to `sample$n_total` with
  `scale = "population"`.
- Intervals use the t distribution if `inference$df` is given for a
  survey design, otherwise the normal distribution.

## Tests

Tests are in `tests/testthat/test-method-<name>.R`. They should compare
the method with something known, not only check that it runs:

- a special case with a known result, here
  [`method_calib()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_calib.md),
- for a derivative, numerical differences (`.num_jac()`),
- a mean from a simulation with known truth; run the long version
  outside the tests and write the result on the help page (bias, mean
  standard error against the standard deviation, coverage, share of
  samples without a solution),
- data without a solution: the result is `NA` with a warning,
- a survey design with equal weights gives the estimates of the data
  frame.

``` r

test_that("exact calibration equals method_calib()", {
  set.seed(1)
  d <- data.frame(x1 = rnorm(1000), x2 = rnorm(1000), w = runif(1000, 1, 3))
  d$y <- 1 + d$x1 + d$x2 + rnorm(1000)
  d$y[runif(1000) > plogis(1.5 - 0.5 * d$y)] <- NA
  for (link in c("logit", "probit", "cloglog")) {
    a <- nmar(y ~ x1 | x2, d, method = method_exact(link = link), weights = w)
    b <- nmar(y ~ x1 | x2, d, method = method_calib(link = link), weights = w)
    expect_equal(c(a$y_hat, a$se), c(b$y_hat, b$se))
    expect_equal(a$model$vcov, b$model$vcov)
  }
  expect_error(nmar(y ~ x1 + I(x1^2) | x2, d, method = "exact"), "as many totals")
})
```

`test-nmar-method.R` checks that every name in `.methods_plain` and
`.methods_options` has an exported function.

## Before a pull request

1.  `devtools::document()`, and `devtools::build_readme()` if
    `README.Rmd` changed. `man/`, `NAMESPACE` and `README.md` are
    generated and committed; do not edit them by hand.
2.  `devtools::test()` and `devtools::check()`.
3.  The method is in the tables of `README.Rmd`, in `NEWS.md` and, with
    its reference, in `DESCRIPTION`.
4.  A new article is listed in `_pkgdown.yml`. The help page states the
    assumptions of the method.
5.  [`spelling::spell_check_package()`](https://docs.ropensci.org/spelling/reference/spell_check_package.html);
    new technical words go to `inst/WORDLIST`.

Discuss new dependencies first. Heavy ones belong to `Suggests`.
