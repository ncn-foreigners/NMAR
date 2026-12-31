# Estimation with nonresponse that is not missing at random

Estimates the population mean of a variable whose missing values depend
on the variable itself. The methods differ in the models that they need,
see *Methods*.

## Usage

``` r
nmar(formula, data, method, trace_level = 0, weights = NULL, counts = NULL)
```

## Arguments

- formula:

  A formula `y ~ a | b`, see Details. The outcome `y` is `NA` for
  nonrespondents.

- data:

  A `data.frame` or a `survey.design` containing the variables
  referenced by `formula`. Sampling weights of a `data.frame` are given
  in `weights`.

- method:

  Name of a method, for example `"calib"`, or the result of its function
  with options, for example `method_calib(link = "probit")`, see
  Details.

- trace_level:

  Integer 0-3; controls verbosity during estimation (default `0`):

  - 0: no output,

  - 1: major steps only (initialization, convergence, final results),

  - 2: also the response model and key diagnostics,

  - 3: also the settings of the solver and further details.

  [`method_induced_logit`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_induced_logit.md)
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
  [`method_multibc`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_multibc.md)
  and
  [`method_multirobust`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_multirobust.md)
  do not support weights.

- counts:

  Numbers of units for a `data.frame` with one row for each combination
  of values, such as a table: a column of `data`, a formula or a numeric
  vector, as for `weights`. A row with count 5 is the same as five equal
  rows; weights and fitted values in the result are those of the single
  units. Counts are numbers of sampled units. Sums of survey weights
  belong to `weights`; both can be given, `weights` is then the weight
  of one unit of the row.

## Value

An object of class `"nmar_result"` with a subclass for the method (for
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

## Details

**Formula:** `y ~ a | b`.

- Left of `|`: the covariates of the outcome model. Methods without an
  outcome model (`"calib"`, `"el"`) reproduce the totals of these
  covariates.

- Right of `|`: the covariates of the selection model, the model for the
  probability of response.

- The outcome `y` is always in the selection model. You can write it
  there to make this visible: `y ~ a | y + b` and `y ~ a | b` are the
  same model. Without it the formula does *not* mean response at random.
  Interactions with `y` are not possible in the formula.

- An instrument, a covariate that stands only left of `|`, is needed to
  identify the effect of `y` (in Heckman's model only right of it).

[`method_multibc()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_multibc.md)
and
[`method_multirobust()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_multirobust.md)
combine several models: their formula is `y ~ a`, and the models are
given in lists.

**Methods:** the name, if the defaults are fine, or the function with
options: `method = "exptilt"` or
`method = method_exptilt(score = "riddles")`.

|  |  |  |
|----|----|----|
| `method` | Function | Method |
| `"calib"` | [`method_calib`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_calib.md) | calibration weighting |
| `"el"` | [`method_el`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_el.md) | empirical likelihood |
| `"exptilt"` | [`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md) | exponential tilting |
| `"exptilt_categorical"` | [`method_exptilt_categorical`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt_categorical.md) | exponential tilting for categorical outcomes |
| `"semiparametric"` | [`method_semiparametric`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_semiparametric.md) | any effect of the covariates on response |
| `"selection"` | [`method_selection`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md) | selection models, Heckman's model |
| `"induced_logit"` | [`method_induced_logit`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_induced_logit.md) | induced logistic regression |
|  | [`method_multibc`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_multibc.md) | multiple bias calibration |
|  | [`method_multirobust`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_multirobust.md) | multiply robust calibration |

## See also

[`summary.nmar_result`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/summary.nmar_result.md),
[`weights.nmar_result`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/weights.nmar_result.md);
for the result:
[`nmar_diagnostics`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md),
[`nmar_replicate`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_replicate.md),
[`nmar_impute`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_impute.md)

## Examples

``` r
set.seed(1)
x1 <- rnorm(500)
x2 <- rnorm(500)
y <- 1 + x1 + x2 + rnorm(500)
y[runif(500) > plogis(1.5 - 0.5 * y)] <- NA
d <- data.frame(y, x1, x2, w = runif(500, 0.5, 2))

# by name; x1 is the instrument
fit <- nmar(y ~ x1 + x2 | x2, data = d, method = "calib")
summary(fit)
#> NMAR Result
#> ------------
#> Estimator: calibration weighting
#> Response model: logit, y + x2
#> Instruments: x1
#> Respondents: 342 of 500
#> Mean of respondents: 0.594924
#> Mean of y: 1.082573 (se 0.101316, 95% CI: 0.883997, 1.281149)
#> 
#> Response model:
#>              Estimate Std. Error   z value Pr(>|z|)
#> (Intercept)  1.616682   0.236075  6.848162 0.000000
#> y           -0.619929   0.128909 -4.809054 0.000002
#> x2          -0.084114   0.144535 -0.581965 0.560590
head(weights(fit, scale = "population"))
#> [1] 1.668581 1.055707 2.139736 1.313999 1.149524 1.113604

# the same model, with the outcome written on the right side
nmar(y ~ x1 + x2 | y + x2, data = d, method = "calib")
#> NMAR Result
#> ------------
#> Estimator: calibration weighting
#> Response model: logit, y + x2
#> Instruments: x1
#> Respondents: 342 of 500
#> Mean of respondents: 0.594924
#> Mean of y: 1.082573 (se 0.101316, 95% CI: 0.883997, 1.281149)

# with options of the method
nmar(y ~ x1 + x2 | x2, data = d, method = method_exptilt(score = "riddles"))
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, Riddles-Kim-Im score
#> Response model: logit, y + x2
#> Instruments: x1
#> Respondents: 342 of 500
#> Mean of respondents: 0.594924
#> Mean of y: 1.048681 (se 0.090959, 95% CI: 0.870405, 1.226956)

# a table with the number of units in each row
tab <- data.frame(vote = c("A", "B", NA, "A", "B", NA), age = rep(c("old", "young"), each = 3),
                  n = c(60, 25, 15, 20, 45, 35))
nmar(vote ~ age, data = tab, method = "exptilt_categorical", counts = n)
#> Warning: Boundary solution: all units of A are estimated to respond. The share of A is the smallest possible with these data. Standard errors are not available (NA).
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, categorical outcome, shares of respondents in cells
#> Response model: logit, voteB
#> Instruments: age
#> Respondents: 150 of 200
#> Shares of vote:
#>   Respondents Estimate SE  2.5 % 97.5 %
#> A    0.533333      0.4 NA     NA     NA
#> B    0.466667      0.6 NA     NA     NA
#> Boundary solution: response probability 1 for A; no standard errors

if (requireNamespace("survey", quietly = TRUE)) {
  # survey design, or sampling weights for a data frame
  des <- survey::svydesign(ids = ~1, weights = ~w, data = d)
  nmar(y ~ x1 + x2 | x2, data = des, method = "el")
  nmar(y ~ x1 + x2 | x2, data = d, method = "el", weights = w)
}
#> NMAR Result
#> ------------
#> Estimator: empirical likelihood
#> Response model: logit, y + x2
#> Instruments: x1
#> Respondents: 342 of 500
#> Population size: 617.1270734 (sum of weights)
#> Mean of respondents: 0.624645
#> Mean of y: 1.091107 (se 0.110613, 95% CI: 0.873781, 1.308433)
```
