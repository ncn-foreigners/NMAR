# Bias of an estimate that assumes response at random

Compares the mean of
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
with the mean that one would get if response depended on covariates
only, and tests the difference.

## Usage

``` r
nmar_bias(object, adjust = c("all", "response"), level = 0.95)
```

## Arguments

- object:

  Result of
  [`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
  with
  [`method_calib`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_calib.md),
  [`method_el`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_el.md),
  [`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
  or
  [`method_selection`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md)`(estimator = "calibration")`.

- adjust:

  Covariates of the estimate under response at random: `"all"`, or only
  those of the `"response"` model. Totals are those of the method, or of
  the sample if the method uses none.

- level:

  Confidence level.

## Value

Object of class `"nmar_bias"`: `estimates` (both means and the
difference with standard errors), `test`, `confint` (interval of the
bias), `bias_ratio`, `relative_bias`, `adjust` and `first_stage`.

## Details

The estimate under response at random uses weights that reproduce the
totals of the covariates, with the same link as the method but without
the outcome in the response model. The difference to the mean of
[`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
is its bias if the response model of
[`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md),
including the instruments, is correct. The test therefore does not
decide between both assumptions: it assumes that the NMAR model is
right.

The standard error of the difference takes into account that both
estimates come from the same sample. In simulations (800 units with 60%
response, 400 samples) it was within 8% of the standard deviation.

`bias_ratio` is the difference divided by the standard error of the
first estimate. It shows how much the bias matters for the usual
confidence interval: a ratio of 0.5 lowers the coverage of a 95%
interval to 92%, a ratio of 1 to 83%. Sverchkov (2024) uses this ratio
as a crude test. It is not one, because it leaves out the sampling error
of the bias, which grows as the instruments weaken.

With weak instruments (F below 10, see
[`nmar_diagnostics`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md))
the interval of the bias is unreliable; see
[`nmar_weak_ci`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_weak_ci.md).

## References

Sverchkov, M. (2024). Testing bias of mean estimates due to not missing
at random nonresponse with application to the Consumer Expenditure
Survey. BLS Statistical Survey Paper ST240120.

## See also

[`nmar_sensitivity`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_sensitivity.md)
for assumptions between both

## Examples

``` r
set.seed(1)
d <- data.frame(age = runif(1000, 25, 64), size = 1 + rpois(1000, 1.5))
d$y <- 7 + 0.03 * d$age - 0.1 * d$size + rnorm(1000, 0, 0.4)
d$y[runif(1000) > plogis(6.3 - 0.8 * d$y + 0.1 * d$size)] <- NA
nmar_bias(nmar(y ~ age + size | size, d, method = method_calib()))
#> Bias of the estimate under response at random
#> Covariates adjusted for: age, size
#> 
#>                     Estimate Std. Error
#> Response at random  8.033100   0.021482
#> Not at random       8.115400   0.029483
#> Bias of the first  -0.082275   0.020525
#> 
#> 95% interval for the bias: [-0.1225, -0.04205], p = 6.11e-05
#> Relative bias: -1.01%; bias / standard error of the first estimate: -3.83
```
