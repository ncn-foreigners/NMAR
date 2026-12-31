# Population totals and their source

Marks totals as known, as estimated from the sample, or as estimated
from another survey, for `totals` of
[`calib_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/calib_engine.md)
and
[`selection_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/selection_engine.md).
The source matters for the standard errors.

## Usage

``` r
nmar_totals(x, vcov = NULL, from = c("known", "sample", "external"))
```

## Arguments

- x:

  Named vector of totals with the names of the model matrix.
  `"(Intercept)"` is the population size.

- vcov:

  Covariance matrix of external totals, or a vector of variances if they
  are uncorrelated.

- from:

  Source of the totals. With `vcov` the default is `"external"`.

## Value

Object of class `"nmar_totals"`.

## Details

`totals` can be

- a named vector: known totals;

- `"sample"`: the weighted totals of the sample (the default of the
  engines), which need the covariates of nonrespondents;

- a survey design of another, independent survey that has the
  covariates: the totals, the population size and their covariance
  matrix are estimated from it;

- the result of
  [`survey::svytotal()`](https://rdrr.io/pkg/survey/man/surveysummary.html)
  for another survey, together with the population size;

- the result of `nmar_totals()`;

- a list of these. If a total occurs twice, the first is used, for
  example `list(c("(Intercept)" = 38e6), other_survey)`.

For
[`el_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/el_engine.md)
the function describes means instead of totals:
`auxiliary_means = nmar_totals(means, vcov = )`.

Totals of another survey have sampling errors. If they are given as
known, the standard errors are too small. As external totals they enter
with their covariance matrix (Fuller, 1998; Opsomer and Erciulescu,
2021).

## References

Fuller, W. A. (1998). Replication variance estimation for two-phase
samples. Statistica Sinica, 8(4), 1153–1164.

Opsomer, J. D., and Erciulescu, A. L. (2021). Replication variance
estimation after sample-based calibration. Survey Methodology, 47(2),
265–277.

## Examples

``` r
set.seed(1)
d <- data.frame(age = runif(1000, 25, 64), size = 1 + rpois(1000, 1.5))
d$y <- 7 + 0.03 * d$age - 0.1 * d$size + rnorm(1000, 0, 0.4)
d$y[runif(1000) > plogis(6.3 - 0.8 * d$y + 0.1 * d$size)] <- NA
known <- c("(Intercept)" = 1e5, size = 2.5e5)
age <- nmar_totals(c(age = 44.5e5), vcov = 20000^2)       # estimate with standard error 20000
nmar(y ~ age + size | size, d, engine = calib_engine(totals = list(known, age)))
#> NMAR Result
#> ------------
#> Estimator: calibration weighting
#> Response model: logit, y + size
#> Instruments: age
#> Respondents: 515 of 1000
#> Population size: 100000 (given), sum of weights: 1000
#> Mean of respondents: 7.984370
#> Mean of y: 8.114285 (se 0.037208, 95% CI: 8.041359, 8.187212)
```
