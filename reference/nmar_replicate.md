# Survey design with NMAR weights, for any statistic of the survey package

Repeats the estimation for replicate weights. The result has a replicate
design of the respondents with the weights of the fit, so that functions
of the package survey give domain means, quantiles or regressions
corrected for nonresponse, with standard errors that include the
estimation of the response model.

## Usage

``` r
nmar_replicate(
  object,
  replicates = NULL,
  refit = TRUE,
  type = NULL,
  B = 500L,
  response_phase = NULL,
  data = NULL,
  seed = NULL,
  cores = 1L,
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
  Weights of all sampled units are needed.

- replicates:

  A replicate design (class `svyrep.design`) with the rows and weights
  of the data.

- refit:

  If `FALSE`, one Newton step replaces the full estimation in each
  replicate. This is faster and never fails.

- type:

  Type of the replicates for
  [`survey::as.svrepdesign()`](https://rdrr.io/pkg/survey/man/as.svrepdesign.html).
  Default: `"mrbbootstrap"` for designs with finite population
  corrections at several stages, otherwise `"auto"` (a jackknife) for up
  to 200 clusters and `"subbootstrap"` for more. The standard error of a
  median needs a bootstrap, not a jackknife.

- B:

  Number of bootstrap samples.

- response_phase:

  See Details.

- data:

  Data frame with the rows of the data of the fit, for statistics of
  variables that are not in these data.

- seed:

  Seed of the random numbers. Results do not depend on `cores`.

- cores:

  Number of processor cores (one on Windows).

- ...:

  Further arguments of
  [`survey::as.svrepdesign()`](https://rdrr.io/pkg/survey/man/as.svrepdesign.html).

## Value

Object of class `"nmar_replicate"`: `design` (replicate design of the
respondents), `estimates`, `se` and `vcov` (mean and coefficients),
`linearisation` (standard error of
[`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)),
`replicates` (matrix) and `n_onestep` (replicates without a solution, in
which one Newton step was used).

## Details

**Use.** `nmar_replicate(fit)$design` is a replicate design. For
example, `survey::svymean(~ z, design)` is the mean of any variable, and
`subset(design, region == 1)` a domain. If the formula has `log(y)`, the
mean of `y` itself is `survey::svymean(~ y, design)`.

The weights need only the response model, not the outcome model. The
mean of the outcome with these weights is that of
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
for
[`method_calib`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_calib.md),
[`method_el`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_el.md)
and
[`method_selection`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md)
without imputation.
[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
and imputation use expected values for nonrespondents, so there both
means differ slightly; `estimates` and `se` then have those of
[`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

**Replicates.** They come from `replicates`, from the design of the data
if it has replicate weights, or from
[`survey::as.svrepdesign()`](https://rdrr.io/pkg/survey/man/as.svrepdesign.html).
For data frames units are resampled. Totals that come from the sample
are computed again in every replicate. Totals of another survey
([`nmar_totals`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_totals.md))
are changed at random according to their covariance matrix (Fuller,
1998). The package svrep has further methods for `replicates`, for
example `as_bootstrap_design()` and `as_gen_boot_design()` (Beaumont and
Patak, 2012).

**Finite population correction.** Replicate weights with such a
correction miss a part of the variance that comes from response. With
`response_phase = TRUE`, the default if this part is not zero, it is
added with random signs. This is not available for
[`method_exptilt()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md).

## References

Beaumont, J.-F., and Patak, Z. (2012). On the generalized bootstrap for
sample surveys with special attention to Poisson sampling. International
Statistical Review, 80(1), 127–148.
[doi:10.1111/j.1751-5823.2011.00166.x](https://doi.org/10.1111/j.1751-5823.2011.00166.x)

Fuller, W. A. (1998). Replication variance estimation for two-phase
samples. Statistica Sinica, 8(4), 1153–1164.

## Examples

``` r
set.seed(1)
d <- data.frame(age = runif(1000, 25, 64), size = 1 + rpois(1000, 1.5), w = 20,
                psu = rep(1:50, each = 20))
d$income <- exp(7 + 0.03 * d$age - 0.1 * d$size + rnorm(1000, 0, 0.4))
d$income[runif(1000) > plogis(6.3 - 0.8 * log(d$income) + 0.1 * d$size)] <- NA
des <- survey::svydesign(ids = ~psu, weights = ~w, data = d)
fit <- nmar(log(income) ~ age + size | size, des, method = method_calib())
r <- nmar_replicate(fit, refit = FALSE)
r
#> Replicate estimates under NMAR nonresponse: 50 replicate weights (JK1)
#> One Newton step per replicate.
#> 
#>                   mean
#> Estimate      8.115400
#> Replicate SE  0.031039
#> Linearised SE 0.031062
#> 
#> Response model:
#>                   Estimate Replicate SE
#> resp:(Intercept)  7.701500     1.996700
#> resp:size         0.040793     0.052151
#> resp:log(income) -0.953320     0.238000
#> 
#> $design: replicate design of the 515 respondents with the final weights (49 df).
survey::svymean(~income, r$design)
#>          mean     SE
#> income 3860.7 125.99
survey::svyby(~income, ~size > 2, r$design, survey::svymean)
#>       size > 2   income       se
#> FALSE    FALSE 4185.149 167.8965
#> TRUE      TRUE 3417.629 139.3949
survey::svyglm(log(income) ~ age, r$design)
#> Call: svrepdesign.default(data = data[d$rows, , drop = FALSE], weights = unname(w1), 
#>     repweights = W, type = "other", scale = rd$scale, rscales = rd$rscales, 
#>     combined.weights = TRUE, mse = TRUE, degf = rd$df)
#> Replicate weight design with 50 replicates and MSE variances.
#> 
#> Call:  survey::svyglm(formula = log(income) ~ age, r$design)
#> 
#> Coefficients:
#> (Intercept)          age  
#>     6.87709      0.02783  
#> 
#> Degrees of Freedom: 514 Total (i.e. Null);  48 Residual
#> Null Deviance:       152.3 
#> Residual Deviance: 102.8     AIC: NA
```
