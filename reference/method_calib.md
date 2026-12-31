# Calibration weighting

Estimates the response model by calibration: respondents weighted by the
inverse of their response probability must reproduce known totals (Chang
and Kott, 2008). No model for the outcome is needed. Use it with
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

## Usage

``` r
method_calib(
  link = c("logit", "probit", "cloglog"),
  totals = NULL,
  reduce = c("gmm", "regression"),
  variance = NULL,
  control = list()
)
```

## Arguments

- link:

  Link of the response model: `"logit"`, `"probit"` or `"cloglog"`.

- totals:

  Population totals as a named vector with the names of the model
  matrix; `"(Intercept)"` is the population size. By default they are
  estimated from the sample, which needs the covariates of
  nonrespondents. They can also come from another survey, see
  [`nmar_totals`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_totals.md).

- reduce:

  Version for more totals than parameters, see Details.

- variance:

  For data frames: `"superpopulation"` (default) or `"finite"`. Survey
  designs use the design.

- control:

  List with any of `maxit` (iterations, default 100), `tol` (tolerance,
  default 1e-10, at most 1e-8) and `n_gh`, `n_gl` (points of the
  numerical integration).

## Value

An object for the argument `method` of
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

## Details

**Formula:** `y ~ a | b`. The response probability depends on `y`, which
is `NA` for nonrespondents, and on the covariates `b`. Totals of all
covariates in `a` and `b` and the population size are reproduced. At
least one covariate must stand only left of `|` (instrument). An
instrument can also be categorical or a nonlinear term, see
Identification in
[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md).

**Assumptions:**

- The response model is correct, including the link.

- Instruments are related to `y`, but do not affect response given `y`
  and `b`.

There is no protection against a wrong response model. A calibration
without a solution is a warning that the model does not fit. Choose
covariates that predict `y` among respondents, and not many in small
samples: with 300 units and 11 totals, 95% intervals covered the true
mean in 84–87% of simulated samples.

**Several solutions:** the equations can have more than one, mostly with
a skewed outcome. The one found from response at random is used, with a
warning.

**More totals than parameters:** two versions are available. `"gmm"`
(Chang and Kott, 2008) has the same or smaller mean squared error in
simulations. `"regression"` (Kott and Liao, 2017, eq. 11) has less bias,
but often several solutions if the outcome is skewed. Otherwise both are
the same.

Standard errors are analytic and include the estimation of the response
model. The mean is divided by the sum of the final weights (Hajek).

## References

Chang, T., and Kott, P. S. (2008). Using calibration weighting to adjust
for nonresponse under a plausible model. Biometrika, 95(3), 555–571.
[doi:10.1093/biomet/asn022](https://doi.org/10.1093/biomet/asn022)

Kott, P. S., and Liao, D. (2017). Calibration weighting for nonresponse
that is not missing at random. Journal of Survey Statistics and
Methodology, 5(2), 159–174.
[doi:10.1093/jssam/smx003](https://doi.org/10.1093/jssam/smx003)

## See also

[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md),
[`method_selection`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md),
[`method_multibc`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_multibc.md),
[`method_el`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_el.md),
[`method_exptilt_categorical`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt_categorical.md)
for categorical outcomes

Tools for the result:
[`nmar_diagnostics`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md),
[`nmar_weak_ci`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_weak_ci.md),
[`nmar_sensitivity`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_sensitivity.md),
[`nmar_bias`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_bias.md),
[`nmar_replicate`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_replicate.md)

## Examples

``` r
set.seed(1)
x1 <- rnorm(1000)
x2 <- rnorm(1000)
y <- 1 + x1 + x2 + rnorm(1000)
y[runif(1000) > plogis(1.5 - 0.5 * y)] <- NA
fit <- nmar(y ~ x1 + x2 | x2, data.frame(y, x1, x2), method = method_calib())
fit
#> NMAR Result
#> ------------
#> Estimator: calibration weighting
#> Response model: logit, y + x2
#> Instruments: x1
#> Respondents: 681 of 1000
#> Mean of respondents: 0.521768
#> Mean of y: 1.031109 (se 0.072586, 95% CI: 0.888844, 1.173374)
```
