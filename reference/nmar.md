# Not Missing at Random Estimation

Interface for NMAR estimation. `nmar()` validates basic inputs and
dispatches to an engine (for example
[`el_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/el_engine.md)).
The engine controls the estimation method and interprets `formula`. See
the engine documentation for model-specific requirements.

## Usage

``` r
nmar(formula, data, engine, trace_level = 0, weights = NULL)
```

## Arguments

- formula:

  A two-sided formula. Engines support a partitioned right-hand side via
  `|`, for example `y_miss ~ block1_vars | block2_vars`. The meaning of
  these blocks is engine-specific (see the engine documentation). In the
  common "missing values indicate nonresponse" workflow, the left-hand
  side is the outcome with `NA` values for nonrespondents.

- data:

  A `data.frame` or a `survey.design` containing the variables
  referenced by `formula`. Sampling weights of a `data.frame` are given
  in `weights`.

- engine:

  An NMAR engine configuration object created by
  [`el_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/el_engine.md),
  [`exptilt_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/exptilt_engine.md),
  or
  [`exptilt_nonparam_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/exptilt_nonparam_engine.md),
  or
  [`induced_logit_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/induced_logit_engine.md).
  This object defines the estimation method and tuning parameters.

- trace_level:

  Integer 0-3; controls verbosity during estimation (default `0`):

  - 0: no output,

  - 1: major steps only (initialization, convergence, final results),

  - 2: also the response model and key diagnostics,

  - 3: also the settings of the solver and further details.

  [`induced_logit_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/induced_logit_engine.md)
  prints nothing.

- weights:

  Sampling weights for a `data.frame`: a column of `data`
  (`weights = w`), a formula (`weights = ~w`) or a numeric vector. They
  are looked up first in `data`, as in
  [`lm`](https://rdrr.io/r/stats/lm.html). The result is that of
  `data = survey::svydesign(ids = ~1, weights = ~w, data = data)`: units
  are taken as sampled independently, and standard errors refer to the
  finite population. If the sample has strata, clusters or a finite
  population correction, give a `survey.design` in `data` instead. Needs
  the package survey.
  [`mbc_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/mbc_engine.md)
  and
  [`multirobust_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/multirobust_engine.md)
  do not support weights.

## Value

An object of class `"nmar_result"` with an engine-specific subclass (for
example `"nmar_result_el"`). Use
[`summary()`](https://rdrr.io/r/base/summary.html),
[`se`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/se.md),
[`confint()`](https://rdrr.io/r/stats/confint.html),
[`weights()`](https://rdrr.io/r/stats/weights.html),
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html), and
[`generics::tidy()`](https://generics.r-lib.org/reference/tidy.html) /
[`generics::glance()`](https://generics.r-lib.org/reference/glance.html)
to access estimates, standard errors, weights, and diagnostics.

## See also

[`el_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/el_engine.md),
[`exptilt_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/exptilt_engine.md),
[`exptilt_nonparam_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/exptilt_nonparam_engine.md),
[`induced_logit_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/induced_logit_engine.md),
[`summary.nmar_result`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/summary.nmar_result.md),
[`weights.nmar_result`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/weights.nmar_result.md)

## Examples

``` r
set.seed(1)
n <- 200
x1 <- rnorm(n)
z1 <- rnorm(n)
x2 <- rnorm(n)
y_true <- 0.5 + 0.3 * x1 + 0.3 * x2 + 0.2 * z1 + rnorm(n, sd = 0.3)
resp <- rbinom(n, 1, plogis(2 + 0.1 * y_true + 0.1 * z1))
if (all(resp == 1)) resp[sample.int(n, 1)] <- 0L
y_obs <- ifelse(resp == 1, y_true, NA_real_)

# Empirical likelihood engine
df_el <- data.frame(Y_miss = y_obs, X = x1, X2 = x2, Z = z1)
eng_el <- el_engine(variance_method = "none")
fit_el <- nmar(Y_miss ~ X + X2 | Z, data = df_el, engine = eng_el)
#> Warning: No empirical likelihood estimate: the equations have no solution, or more iterations are needed: control = list(maxit = 500)
summary(fit_el)
#> NMAR Result
#> ------------
#> Estimator: empirical likelihood
#> Response model: logit, 
#> Instruments: X, X2
#> Respondents: 174 of 200
#> Mean of respondents: 0.494910
#> Mean of Y_miss: NA, the equations have no solution, or more iterations are needed: control = list(maxit = 500)

# \donttest{
# Exponential tilting engine
dat_et <- data.frame(y = y_obs, x2 = z1, x1 = x1)
eng_et <- exptilt_engine(
  y_dens = "normal",
  family = "logit",
  variance_method = "none"
)
fit_et <- nmar(y ~ x2 | x1, data = dat_et, engine = eng_et)
summary(fit_et)
#> NMAR Model Summary (Exponential tilting)
#> =================================
#> y mean: 0.468654
#> Converged: TRUE 
#> Variance method: none 
#> Total units: 200 
#> Respondents: 174 
#> Call: nmar(y ~ x2 | x1, data = <data.frame: N=200>, engine = exponential_tilting)
#> 
#> Response-model (theta) coefficients:
#>   (Intercept)          : 1.524344
#>   x1                   : -0.620696
#>   y                    : 1.117354

# Survey design
if (requireNamespace("survey", quietly = TRUE)) {
  w <- runif(n, 0.5, 2)
  des <- survey::svydesign(ids = ~1, weights = ~w,
                           data = data.frame(Y_miss = y_obs, X = x1, X2 = x2, Z = z1))
  eng_svy <- el_engine(variance_method = "none")
  fit_svy <- nmar(Y_miss ~ X + X2 | Z, data = des, engine = eng_svy)
  summary(fit_svy)

  # The same with the argument `weights`
  nmar(Y_miss ~ X + X2 | Z, data = df_el, engine = eng_svy, weights = w)
}
#> Warning: No empirical likelihood estimate: the equations have no solution, or more iterations are needed: control = list(maxit = 500)
#> Warning: No empirical likelihood estimate: the equations have no solution, or more iterations are needed: control = list(maxit = 500)
#> NMAR Result
#> ------------
#> Estimator: empirical likelihood
#> Response model: logit, 
#> Instruments: X, X2
#> Respondents: 174 of 200
#> Population size: 249.0937219 (sum of weights)
#> Mean of respondents: 0.494978
#> Mean of Y_miss: NA, the equations have no solution, or more iterations are needed: control = list(maxit = 500)

# Bootstrap variance usage
# future.apply is optional, if installed, bootstrap may run in parallel under
# the user's future::plan()
set.seed(2)
eng_boot <- el_engine(
  variance_method = "bootstrap",
  bootstrap_reps = 20
)
fit_boot <- nmar(Y_miss ~ X + X2 | Z, data = df_el, engine = eng_boot)
#> Warning: No empirical likelihood estimate: the equations have no solution, or more iterations are needed: control = list(maxit = 500)
se(fit_boot)
#> [1] NA
# }
```
