# Sensitivity to instruments that affect response directly

All methods assume that the instruments do not affect response given the
outcome and the response covariates. The data cannot prove this. This
function replaces the assumption by fixed direct effects of the
instruments, repeats the estimation and shows how the mean changes.

## Usage

``` r
nmar_sensitivity(
  object,
  kappa = NULL,
  covariates = NULL,
  direction = NULL,
  reference = NULL,
  level = 0.95,
  phi = NULL
)

# S3 method for class 'nmar_sensitivity'
plot(
  x,
  estimator = rownames(x$union),
  xlab = expression(kappa),
  ylab = NULL,
  col = "#1f5a99",
  ...
)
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

- kappa:

  Values of \\\kappa\\, instead of `phi`. Zero is always included.

- covariates:

  Names of the instruments (columns of the model matrix) that may have a
  direct effect. Default: all.

- direction:

  Named vector used instead of \\b\\, for example `c(age = 0.01)`. Needs
  `kappa`.

- reference:

  A value of the mean. The function reports the \\\kappa\\ closest to
  zero at which the estimate and its interval reach it.

- level:

  Confidence level.

- phi:

  Values of \\\phi\\ between 0 and 1. Default: 0, 0.25, 0.5, 0.75 and 1.

- x:

  Object made by `nmar_sensitivity()`.

- estimator:

  Column of `x$path` to draw, for results of
  [`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
  only `"mean"`.

- xlab, ylab:

  Labels of the axes.

- col:

  Color of the line; the band has a lighter shade.

- ...:

  Further arguments of
  [`plot.default`](https://rdrr.io/r/graphics/plot.default.html).

## Value

Object of class `"nmar_sensitivity"`: `path` (one row per \\\kappa\\:
`phi`, `gamma_y`, `mean`, standard errors, J test, `strength`), `ppma`
(results at \\\phi\\ = 0, 0.5 and 1), `union` (union of the intervals),
`mar` (results at \\\gamma_y = 0\\), `reference`, `benchmark` (strength
of the terms of the response model) and `local` (derivatives of the mean
with respect to each direct effect).

## Details

**Direct effects.** They are \\\kappa b\\, where \\b\\ are the
coefficients of the instruments in a regression of the outcome. So
\\\kappa\\ is the direct effect per unit of the outcome that the
instruments predict, and it can be compared with \\\gamma_y\\, the
coefficient of the outcome in the response model. This is the direction
in which the totals say nothing about the true value.

**From NMAR to response at random.** \\\kappa = 0\\ is the assumption of
the method. With growing \\\kappa\\ (of the sign of \\\gamma_y\\) the
covariates take over the effect of the outcome, until \\\gamma_y = 0\\:
response at random. Results are shown on the scale of proxy
pattern-mixture analysis (Andridge and Little, 2011), \\\phi = \gamma_y
/ (\gamma_y + \kappa \rho)\\, \\\rho\\ the ratio of the standard
deviations of \\b'x\\ and \\y\\ among respondents given the response
covariates. \\\phi = 1\\ is the result of
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md),
\\\phi = 0\\ response at random. This range does not contain an effect
of the outcome that the method understates; give values of `kappa` with
the opposite sign for that. It is narrow if \\\gamma_y\\ is close to
zero, whatever its standard error.

**Intervals.** The standard errors treat the direct effects as known. If
the true value lies in the range of `kappa`, the union of the intervals
covers the mean with at least the nominal probability in large samples
(Conley, Hansen and Rossi, 2012). The range must come from subject
knowledge. As an aid, `strength` compares the direct effects with the
effects of the outcome and of the response covariates.

**Plot.** [`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows
the mean with a confidence band for each \\\kappa\\. The circle is the
result of
[`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md),
the triangle response at random. The upper axis shows \\\phi\\.

## References

Andridge, R. R., and Little, R. J. A. (2011). Proxy pattern-mixture
analysis for survey nonresponse. Journal of Official Statistics, 27(2),
153–180.

Conley, T. G., Hansen, C. B., and Rossi, P. E. (2012). Plausibly
exogenous. The Review of Economics and Statistics, 94(1), 260–272.
[doi:10.1162/REST_a_00139](https://doi.org/10.1162/REST_a_00139)

## See also

[`nmar_bias`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_bias.md)
for the difference to response at random with a test

## Examples

``` r
set.seed(1)
d <- data.frame(age = runif(1000, 25, 64), size = 1 + rpois(1000, 1.5))
d$y <- 7 + 0.03 * d$age - 0.1 * d$size + rnorm(1000, 0, 0.4)
d$y[runif(1000) > plogis(6.3 - 0.8 * d$y + 0.1 * d$size)] <- NA
fit <- nmar(y ~ age + size | size, d, method = method_calib())
s <- nmar_sensitivity(fit)
s
#> Sensitivity to the exclusion restriction
#> 
#> Direct effects on response: delta = kappa * (age = 0.0258)
#> kappa is the direct effect per unit of y predicted by these covariates;
#> compare gamma_y = -0.953 (SE 0.24) at kappa = 0.
#> phi is the scale of proxy pattern-mixture analysis: 1 = no direct effect (exclusion
#> restriction), 0 = no effect of y (response at random); NA outside [0, 1].
#> 
#>   kappa  phi gamma_y   mean  lower  upper strength
#>  -0.959 0.00   0.000 8.0331 7.9761 8.0902     0.28
#>  -0.809 0.25  -0.148 8.0460 7.9890 8.1031     0.23
#>  -0.617 0.50  -0.338 8.0626 8.0056 8.1196     0.18
#>  -0.361 0.75  -0.593 8.0846 8.0274 8.1419     0.10
#>   0.000 1.00  -0.953 8.1154 8.0576 8.1732     0.00
#> 
#> Union of the 95% intervals over this range:
#>       lower  upper
#> mean 7.9761 8.1732
#> 
#> strength: SD of the direct effect in the linear predictor, given the response-model
#> covariates. For comparison: size 0.05, y 0.5.
#> 
#> Change of the estimates if one covariate has a direct effect of strength 0.1:
#>       mean
#> age 0.0294
plot(s)

nmar_sensitivity(fit, kappa = c(-0.2, 0.2))
#> Sensitivity to the exclusion restriction
#> 
#> Direct effects on response: delta = kappa * (age = 0.0258)
#> kappa is the direct effect per unit of y predicted by these covariates;
#> compare gamma_y = -0.953 (SE 0.24) at kappa = 0.
#> phi is the scale of proxy pattern-mixture analysis: 1 = no direct effect (exclusion
#> restriction), 0 = no effect of y (response at random); NA outside [0, 1].
#> 
#>  kappa  phi gamma_y   mean  lower  upper strength
#>   -0.2 0.87  -0.753 8.0984 8.0410 8.1558    0.058
#>    0.0 1.00  -0.953 8.1154 8.0576 8.1732    0.000
#>    0.2   NA  -1.150 8.1322 8.0740 8.1905    0.058
#> 
#> Union of the 95% intervals over this range:
#>      lower  upper
#> mean 8.041 8.1905
#> 
#> Estimates at phi = 0 (response at random), 0.5 and 1 (exclusion restriction):
#>       phi=0 phi=0.5  phi=1
#> mean 8.0331  8.0626 8.1154
#> 
#> strength: SD of the direct effect in the linear predictor, given the response-model
#> covariates. For comparison: size 0.05, y 0.5.
#> 
#> Change of the estimates if one covariate has a direct effect of strength 0.1:
#>       mean
#> age 0.0294
```
