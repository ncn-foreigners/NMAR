# Developing a New NMAR Estimator

## Developing a New NMAR Estimator in the `NMAR` Package

This guide explains how to add and integrate a new Not Missing at Random
(NMAR) statistical estimator into `NMAR`, following the architecture
used by the empirical likelihood engine and emphasizing a clean
separation of concerns:

- Shared, reusable utilities live in `R/shared_*.R` (scaling, families,
  bootstrap, numerics, weights, verbosity).
- Estimator-specific math and code live in `R/engines_<method>_*.R`.

> Repository conventions
>
> - Sources are in `R/`. The file name gives the place of the code:
>   `R/engines_el_impl_core.R` is the core of the `el` engine,
>   `R/shared_scaling.R` is shared by all engines.
> - `man/`, `NAMESPACE` and `README.md` are generated and committed. Do
>   not edit them by hand: run `devtools::document()` and
>   `devtools::build_readme()`.
> - In development, prefer `devtools::load_all()` over
>   [`library(NMAR)`](https://github.com/ncn-foreigners/NMAR) so you
>   always load the current working tree.
> - If you change roxygen comments, run `devtools::document()` and
>   commit the result.
> - Use testthat v3 under `tests/testthat/` and run `devtools::test()`
>   before opening a PR.
> - Recommended before publishing:
>   `R CMD check . --no-manual --as-cran`.
> - Optional repo tooling: `pre-commit run --all-files` (styling, README
>   render, roxygenize, and other guards).
> - Use roxygen2 for documentation. Do not edit `NAMESPACE` directly.

------------------------------------------------------------------------

### 0) General guidelines

1.  Prefer small, pure functions with clear inputs/outputs. Fail loudly
    with informative [`stop()`](https://rdrr.io/r/base/stop.html)
    messages.
2.  Prefer type-stable iteration
    ([`vapply()`](https://rdrr.io/r/base/lapply.html),
    [`lapply()`](https://rdrr.io/r/base/lapply.html), explicit loops)
    over [`sapply()`](https://rdrr.io/r/base/lapply.html).
3.  Avoid adding new dependencies without prior discussion. Prefer base
    R and existing shared infrastructure.
4.  Reuse `R/shared_*.R` for method-agnostic components (scaling,
    families, bootstrap, numerics).
5.  Use S3 with explicit constructors and validators for engine and
    result objects.
6.  Keep a single, predictable execution path. Avoid unnecessary nesting
    and multi-modal behavior (KISS/YAGNI).

### 0.1) Minimal developer checklist

- Add a function `method_<method>()` with `@export` and
  `@keywords engine`. It checks the options and returns them as an
  object of class `nmar_engine_<method>`, called engine below.
- Add its name to `.methods_plain` in `R/nmar.R` if it works without
  options, otherwise to `.methods_options`, and its label to
  `.method_of_label()` in `R/S3_nmar_engine_methods.R`.
- Add `run_engine.nmar_engine_<method>()` with
  `@exportS3Method run_engine nmar_engine_<method>`.
- Implement a method generic `<method>()` and class methods
  `<method>.data.frame()` and `<method>.survey.design()` (as needed).
- Construct results with
  [`new_nmar_result()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/new_nmar_result.md)
  and return class `nmar_result_<method>`.
- Add tests under `tests/testthat/` (at least: smoke test, argument
  validation, and one regression test).
- Refresh generated files and validate: `devtools::document()`, then
  `devtools::test()`.
- If you add a developer article or vignette, register it in
  `_pkgdown.yml`. Note that this guide is intentionally excluded from
  the package tarball via `.Rbuildignore` but can still be built into
  the pkgdown site from source.

### 1) Overview of the package flow

User workflow:

1.  User calls `nmar(formula = ..., data = ..., method = "<method>")`,
    or `method = method_<method>(...)` with options.
2.  [`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
    creates the engine object if `method` is a name, and removes the
    outcome from the right side of `|` if it stands there on its own.
3.  [`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
    validates inputs and dispatches to
    `run_engine(engine, formula, data, trace_level)` by S3.
4.  The engine’s `run_engine.nmar_engine_<method>()` builds arguments
    from the engine configuration and calls an internal method-specific
    generic (e.g.,
    [`el()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/el.md)),
    which dispatches on `data` type:
    - `*.data.frame(...)` for IID data
    - `*.survey.design(...)` for complex surveys
5.  The method computes the estimator and returns a result object of
    class `c("nmar_result_<method>", "nmar_result")` containing the
    primary estimand and supporting data for S3 methods.

------------------------------------------------------------------------

### 2) What to implement for a new estimator

Assume your engine will be named `<method>` (e.g., `exptilt2`, `abc`,
etc.).

Create the following files. Each name below gets the prefix
`R/engines_<method>_`, and `impl/` becomes `impl_` (for example
`R/engines_<method>_impl_constructors.R`):

#### 1) `engine.R` - function with the options

``` r

method_name <- function(   # method_<method>
  standardize = TRUE,
  variance_method = c("bootstrap", "none"),
  bootstrap_reps = 500,
  auxiliary_means = NULL,
  ...
) {
  validator_assert_scalar_logical(standardize, name = "standardize")
  variance_method <- match.arg(variance_method)

  engine <- list(
    standardize = standardize,
    variance_method = variance_method,
    bootstrap_reps = bootstrap_reps,
    auxiliary_means = auxiliary_means,
    ...
  )
  class(engine) <- c("nmar_engine_<method>", "nmar_engine")
  engine
}
```

Important: add `@keywords engine` in roxygen

#### 2) `run_engine.R` - run_engine method

``` r
#' @exportS3Method run_engine nmar_engine_<method>
run_engine.nmar_engine_<method> <- function(engine, formula, data, trace_level = 0) {
  args <- list(
    data = data,
    formula = formula,
    standardize = engine$standardize,
    auxiliary_means = engine$auxiliary_means,
    variance_method = engine$variance_method,
    bootstrap_reps = engine$bootstrap_reps,
    trace_level = trace_level
  )
  fit <- do.call(method, args)
  if (!inherits(fit, "nmar_result_<method>")) stop("Expected nmar_result_<method>.", call. = FALSE)
  fit
}
```

#### 3) `impl/<method>.R` - define the method generic

``` r

#' @param data A data.frame or survey.design.
#' @keywords internal
method <- function(data, ...) UseMethod("method")
```

#### 4) `impl/dataframe.R` - method for IID data

``` r

#' @keywords internal
method.data.frame <- function(data, formula, standardize = TRUE, auxiliary_means = NULL, ...) {
  # Prepare inputs, you may adapt from EL's el_prepare_inputs() pattern
  parsed <- build_method_inputs(data, formula)
  estimation_data <- parsed$data
  obs_idx <- which(parsed$respondent_mask)

  # Build design matrices supplied by the engine-specific parser
  Z_un <- parsed$missingness_design
  X_un <- parsed$auxiliary_matrix
  has_aux <- !is.null(X_un) && ncol(X_un) > 0

  # Resolve auxiliary means before scaling,
  # if your estimator uses auxiliary moment constraints, you must define what
  # "population means" mean in your workflow:
  # - If auxiliaries are observed for all sampled units, a common default is
  #   colMeans(X_un) (iid) or design-weighted means (survey).
  # - If only respondents are observed, you typically require user input.
  mu_x <- if (has_aux) auxiliary_means else numeric(0)
  if (has_aux && is.null(mu_x)) {
    if (anyNA(X_un)) {
      stop("Cannot compute auxiliary means when auxiliaries contain NA; supply auxiliary_means instead.", call. = FALSE)
    }
    mu_x <- colMeans(X_un)
  }
  if (has_aux && (is.null(names(mu_x)) || !setequal(names(mu_x), colnames(X_un)))) {
    stop("auxiliary_means must be a named numeric vector matching auxiliary columns.", call. = FALSE)
  }

  # Shared scaling
  sc <- validate_and_apply_nmar_scaling(
    standardize = standardize,
    has_aux = has_aux,
    response_model_matrix_unscaled = Z_un,
    aux_matrix_unscaled = if (is.null(X_un)) matrix(nrow = nrow(Z_un), ncol = 0) else X_un,
    mu_x_unscaled = mu_x
  )

  # Solve on the scaled space
  fit <- method_solve_core(
    full_data = estimation_data,
    respondent_data = estimation_data[obs_idx, ],
    response_model_matrix_scaled = sc$response_model_matrix_scaled,
    auxiliary_matrix_scaled = sc$auxiliary_matrix_scaled,
    mu_x_scaled = sc$mu_x_scaled,
    ...
  )

  # Unscale coefficients/vcov if you report missingness-model parameters
  # beta_unscaled <- unscale_coefficients(fit$beta_scaled, fit$vcov_scaled, sc$recipe)

  # Wrap into a standard result object
  new_nmar_result_method(
    y_hat = fit$y_hat,
    se = fit$se,
    coefficients = fit$model$coefficients,
    vcov = fit$model$vcov,
    diagnostics = fit$diagnostics
  )
}
```

#### 5) `impl/survey.R` - method for survey.design

Follow EL’s `el.survey.design` pattern:

- Construct full-sample and respondent-only designs using
  [`subset()`](https://rdrr.io/r/base/subset.html).
- Get analysis weights via `weights(design)` and set
  `N_pop <- sum(weights(design))` on the analysis scale.
- For design-based degrees of freedom, consider `survey::degf(design)`
  (when available).
- For design-based variance built from score totals, you may compute
  `survey::svytotal(~ scores, design)` and use
  [`vcov()`](https://rdrr.io/r/stats/vcov.html).

#### 6) `impl/equations.R` / `impl/jacobian.R`

If your estimator uses a system of estimating equations and an analytic
Jacobian, define and document them here.

#### 7) `impl/variance.R`

Add an option to use shared bootstrap variance helpers
([`bootstrap_variance()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/bootstrap_variance.md))
for IID or survey designs.

#### 8) `impl/constructors.R` - results

Call
[`new_nmar_result()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/new_nmar_result.md)
inside your constructor so the object carries class
`c("nmar_result_<method>", "nmar_result")` and shares the standard
layout:

- Scalars: `y_hat` (primary estimate), `estimate_name`, `se`,
  `converged`.
- Lists: `model` (coefficients/vcov), `weights_info`, `sample`,
  `inference`, `diagnostics`, `meta`, `extra`.

Populate only fields in the shared schema. Put engine-specific objects
under `extra`. Call `new_nmar_result(estimate = ...)` rather than
assigning `y_hat` directly. The helper attaches classes, adds the parent
`"nmar_result"` class, and routes the object through
[`validate_nmar_result()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/validate_nmar_result.md)
so missing pieces are filled with safe defaults.

Minimal constructor example (inside
`R/engines_<method>_impl_constructors.R`):

``` r

#' @keywords internal
new_nmar_result_method <- function(y_hat, se,
                                   estimate_name = NA_character_,
                                   coefficients = NULL, vcov = NULL,
                                   weights = NULL,
                                   sample = list(),
                                   inference = list(),
                                   diagnostics = list(),
                                   meta = list(engine_name = "<method>", call = NULL, formula = NULL),
                                   extra = list(),
                                   converged = TRUE) {
  new_nmar_result(
    estimate = y_hat,
    estimate_name = estimate_name,
    se = se,
    converged = converged,
    model = list(coefficients = coefficients, vcov = vcov),
    weights_info = list(values = weights, trimmed_fraction = NA_real_),
    sample = sample,
    inference = inference,
    diagnostics = diagnostics,
    meta = meta,
    extra = extra,
    class = "nmar_result_<method>"
  )
}
```

#### 9) `s3.R` - S3 methods for your result class

Implement, or rely on parent defaults:

- `print.nmar_result_<method>()`, `summary.nmar_result_<method>()`
  (optional). When overriding, call
  [`NextMethod()`](https://rdrr.io/r/base/UseMethod.html) first to reuse
  the parent output and then append estimator-specific details.
- [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html), `tidy()`,
  `glance()`: these work out of the box as long as you populate the
  shared schema.
- Optional accessors:
  [`weights()`](https://rdrr.io/r/stats/weights.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html), etc., if your engine
  exposes them.

------------------------------------------------------------------------

### 3) Reusing shared infrastructure

Use these shared modules (`R/shared_*.R`):

#### Scaling

- [`validate_and_apply_nmar_scaling()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/validate_and_apply_nmar_scaling.md)
  to standardize `Z`/`X` and auxiliary means before solving, returning
  an `nmar_scaling_recipe` for unscaling.
- [`unscale_coefficients()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/unscale_coefficients.md)
  to map scaled coefficients and vcov back to the original scale for
  reporting.
- Intercept is never scaled. Constant columns get sd = 1.

#### Response model families

- [`logit_family()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/logit_family.md)
  /
  [`probit_family()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/probit_family.md)
  expose `linkinv`, `mu.eta`, `d2mu.deta2`, and `score_eta` for
  link-agnostic estimating equations and Jacobians.
- Probit uses a tail-stable log-ratio for `phi/Phi`.

#### Bootstrap variance

- [`bootstrap_variance()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/bootstrap_variance.md)
  is an internal helper that handles `data.frame` and `survey.design`
  inputs (it is not a formal exported S3 generic).
- IID: resample rows and rerun the estimator.
- Survey: convert to bootstrap replicate weights
  ([`svrep::as_bootstrap_design()`](https://bschneidr.github.io/svrep/reference/as_bootstrap_design.html)),
  then pass replicate estimates and the design’s `scale`/`rscales`/`mse`
  directly to
  [`survey::svrVar()`](https://rdrr.io/pkg/survey/man/svrVar.html).
- Engines may pass a `resample_guard(indices, data)` in the IID case to
  reject structurally invalid resamples (e.g., those with zero
  respondents).
- For survey designs, `survey_na_policy` controls how failed replicates
  are handled:
  - `"strict"` (default): any non-finite replicate estimate is an error.
  - `"omit"`: failed replicates are dropped and the corresponding
    `rscales` entries are removed before calling
    [`svrVar()`](https://rdrr.io/pkg/survey/man/svrVar.html).

------------------------------------------------------------------------

### 4) Engine boundaries and naming

- Do not call helpers from the `impl` files of other engines. Engines
  should depend only on `R/shared_*.R` and their own
  `R/engines_<method>_impl_*.R`.
- Prefix engine-specific helpers with `<method>_` (e.g., `el_...` for
  empirical likelihood) to signal ownership and avoid accidental reuse.
- The parent S3 class `nmar_result` provides default methods (`vcov`,
  `confint`, `tidy`, `glance`, `coef`, `fitted`, `weights`, `formula`,
  `se`). Implement child print/summary only if you need extra
  presentation.

#### Developer notes: `nmar_result` schema and conventions

All NMAR engines should construct result objects via
[`new_nmar_result()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/new_nmar_result.md)
(or a thin engine wrapper such as `new_nmar_result_el()`). The shared
parent class has the following schema:

- Scalars:
  - `y_hat`: numeric scalar primary estimand (e.g., adjusted mean).
  - `estimate_name`: label for the estimand (usually the outcome
    variable name).
  - `se`: numeric scalar standard error (may be `NA_real_` if
    unavailable).
  - `converged`: logical flag indicating solver success.
- Lists:
  - `model`: list with
    - `coefficients`: missingness-model coefficients (or `NULL`),
    - `vcov`: covariance matrix for `coefficients` (or `NULL`),
    - engine-specific extras such as `nuisance`.
  - `weights_info`: list with
    - `values`: unnormalized analysis weights or masses on the engine’s
      scale,
    - `trimmed_fraction`: fraction of mass trimmed (numeric, `NA_real_`
      when not used).
  - `sample`: list with
    - `n_total`: population size on the analysis scale,
    - `n_respondents`: number of respondents,
    - `is_survey`: logical; `TRUE` for survey designs,
    - `design`: underlying `survey.design` object when applicable.
  - `inference`: list with
    - `variance_method`: label such as `"none"` or `"bootstrap"`,
    - `df`: degrees of freedom for t-based inference (numeric, may be
      `NA_real_`),
    - `message`: variance-related notes (character, may be
      `NA_character_`).
  - `diagnostics`: list for engine-specific diagnostics (Jacobian
    condition numbers, equation residuals, denominator summaries, and so
    on).
  - `meta`: list with
    - `engine_name`: short engine label (for printing),
    - `call`: outer
      [`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
      call,
    - `formula`: estimation formula.
  - `extra`: list for any additional engine-specific objects (for
    example `nmar_scaling_recipe`, fitted probabilities, or cached raw
    structures).

[`validate_nmar_result()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/validate_nmar_result.md)
is the single authority on this schema. It normalises and type-checks
objects so that parent S3 methods can rely on the presence and shape of
these fields. Engine constructors supply whatever information they have
and let the validator back-fill missing components with safe defaults.

Two conventions are important for engines that want to reuse the parent
methods:

- **Weights:** if you want
  [`weights()`](https://rdrr.io/r/stats/weights.html) to return analysis
  weights, store unnormalised masses in `weights_info$values` and the
  population size in `sample$n_total`. The shared
  [`weights.nmar_result()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/weights.nmar_result.md)
  method then returns probability weights (`scale = "probability"`) and
  population weights (`scale = "population"`) that satisfy the
  documented sum relationships (up to numerical precision), even under
  trimming. Engines that use a different weighting concept can either
  map into this convention or provide an engine-specific
  `weights.nmar_result_<method>()`.

- **Inference:** parent methods
  ([`confint()`](https://rdrr.io/r/stats/confint.html), `tidy()`,
  `glance()`, `coef(summary())`, `confint(summary())`) use
  `inference$df` together with `sample$is_survey` to decide between t-
  and normal-based quantiles. Engines that provide design-based degrees
  of freedom should populate `df`. Those that do not can leave it as
  `NA_real_`, in which case normal-based inference is used.

As long as a new engine adheres to these conventions and calls
[`new_nmar_result()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/new_nmar_result.md),
it automatically inherits a consistent interface for
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`confint()`](https://rdrr.io/r/stats/confint.html), `tidy()`,
`glance()`, [`coef()`](https://rdrr.io/r/stats/coef.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
[`weights()`](https://rdrr.io/r/stats/weights.html),
[`formula()`](https://rdrr.io/r/stats/formula.html),
[`se()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/se.md),
[`summary()`](https://rdrr.io/r/base/summary.html), and
[`print()`](https://rdrr.io/r/base/print.html).
