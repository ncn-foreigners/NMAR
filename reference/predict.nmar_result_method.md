# Predicted values and residuals for NMAR results

Expected values of the outcome and response probabilities given the
covariates, and residuals of respondents, for methods with an outcome
model:
[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
and
[`method_selection`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md).

## Usage

``` r
# S3 method for class 'nmar_result_method'
predict(
  object,
  newdata = NULL,
  type = c("nonrespondents", "respondents", "population", "response"),
  ...
)

# S3 method for class 'nmar_result_method'
residuals(object, type = c("response", "pit"), ...)
```

## Arguments

- object:

  Result of
  [`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
  with
  [`method_exptilt()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
  or
  [`method_selection()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md).

- newdata:

  Data frame with the covariates of both models. By default the data of
  the fit.

- type:

  For [`predict()`](https://rdrr.io/r/stats/predict.html) the expected
  value of the outcome of `"nonrespondents"`, of `"respondents"` or of
  all units (`"population"`), or the probability of `"response"`. For
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) `"response"`,
  the outcome minus its expected value among respondents, or `"pit"`,
  the distribution function among respondents at the outcome. The latter
  are uniform on (0, 1) if the model of a continuous outcome is correct.

- ...:

  Ignored.

## Value

A numeric vector. [`predict()`](https://rdrr.io/r/stats/predict.html):
one value per row of the data, `NA` if covariates are missing or the
unit has weight zero.
[`residuals()`](https://rdrr.io/r/stats/residuals.html): one value per
respondent, named by the row of the data.

## Details

The response model contains the outcome. Given the covariates only, the
response probability is its mean over the distribution of the outcome
(`type = "response"`).
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) gives the
probabilities of respondents given their outcome as well.

The expected values of nonrespondents rest on the outcome model and the
response model. No data can show whether they are right. See
[`nmar_gof`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_gof.md)
for the part that can be checked, the distribution among respondents.

The outcome is on the scale of the model: if the formula has `log(y)`,
these are values of `log(y)`.

## See also

[`nmar_impute`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_impute.md)
for random values instead of expected values

## Examples

``` r
set.seed(1)
d <- data.frame(x1 = rnorm(500), x2 = rnorm(500))
d$y <- 1 + d$x1 + d$x2 + rnorm(500)
d$y[runif(500) > plogis(1.5 - 0.5 * d$y)] <- NA
fit <- nmar(y ~ x1 + x2 | x2, d, method = method_exptilt())
head(cbind(d, predicted = predict(fit), p = predict(fit, type = "response")))
#>           x1          x2         y  predicted         p
#> 1 -0.6264538  0.07730312        NA  0.9300547 0.7575927
#> 2  0.1836433 -0.29686864  1.998707  1.3134648 0.7173279
#> 3 -0.8356286 -1.18324224 -1.889648 -0.3791034 0.8724729
#> 4  1.5952808  0.01129269  2.817305  2.8377505 0.5130104
#> 5  0.3295078  0.99160104        NA  2.5914837 0.5410960
#> 6 -0.8204684  1.59396745        NA  2.1107091 0.6039940
predict(fit, data.frame(x1 = 0:1, x2 = 0))
#> [1] 1.415627 2.300771
hist(residuals(fit, "pit"))
```
