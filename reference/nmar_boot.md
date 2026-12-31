# Parametric bootstrap of the mean

Generates new samples from the fitted models and repeats the estimation
(Pfeffermann and Sikov, 2011, Section 5). Use it to check the analytic
standard errors in small samples.

## Usage

``` r
nmar_boot(
  object,
  B = 500L,
  type = c("conditional", "unconditional"),
  seed = NULL,
  cores = 1L
)
```

## Arguments

- object:

  Result of
  [`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
  with
  [`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
  or
  [`method_selection`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md)`(estimator = "calibration")`,
  without `informative = TRUE`.

- B:

  Number of bootstrap samples.

- type:

  See Details. The equations of
  [`method_exptilt()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
  contain the nonrespondents, so for it only `"unconditional"` is
  available, which is then the default.

- seed:

  Seed of the random numbers. Results do not depend on `cores`.

- cores:

  Number of processor cores (one on Windows).

## Value

Object of class `"nmar_boot"`: `original` (estimate of
[`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)),
`mean` and `se` of the bootstrap estimates, `se_err` (for
`"unconditional"`, standard deviation of the estimate minus the mean of
the generated sample), `se_par` (coefficients), `replicates` (matrix)
and `n_failed` (samples without a solution, which are left out).

## Details

`"conditional"` draws new outcomes of the respondents and keeps
everything else. `"unconditional"` draws new outcomes and new response
indicators for the whole sample, so the number of respondents varies.

**Not the same variance as in
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).**
The covariates of the sample are fixed, and clusters and strata are
ignored. The bootstrap leaves out the variation between samples, so its
standard errors are usually smaller than those of
[`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).
For the full variance with resampling use
[`nmar_replicate`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_replicate.md).
The samples come from the fitted models, so the results do not show what
happens if these are wrong.

## References

Pfeffermann, D., and Sikov, A. (2011). Imputation and estimation under
nonignorable nonresponse in household surveys with missing covariate
information. Journal of Official Statistics, 27(2), 181–209.

## Examples

``` r
set.seed(1)
d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
d$y <- 1 + d$x1 + d$x2 + rnorm(300)
d$y[runif(300) > plogis(1.5 - 0.5 * d$y)] <- NA
fit <- nmar(y ~ x1 + x2 | x2, d, method = method_exptilt())
nmar_boot(fit, B = 50, seed = 1)
#> Parametric bootstrap (unconditional), B = 50 (0 failed)
#> 
#>                       mean
#> Original         1.1475800
#> Bootstrap mean   1.2082800
#> Bootstrap SE     0.1243610
#> SE of (Y - Ybar) 0.0789559
```
