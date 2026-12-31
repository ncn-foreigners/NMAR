# Goodness-of-fit tests of the outcome model

Tests whether the models describe the distribution of the outcome among
respondents. Only this part of an NMAR model can be checked with the
data.

## Usage

``` r
nmar_gof(object, B = 500L, seed = NULL, cores = 1L, G = 10L)
```

## Arguments

- object:

  Result of
  [`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
  with
  [`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
  or
  [`method_selection`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md)`(estimator = "calibration")`.

- B:

  Number of bootstrap samples.

- seed:

  Seed of the random numbers. Results do not depend on `cores`.

- cores:

  Number of processor cores (one on Windows).

- G:

  Number of groups.

## Value

Object of class `"nmar_gof"` with `statistic`, `p.value`, the number `B`
of bootstrap samples with a solution and their statistics `boot`.

## Details

**Continuous outcomes.** The distribution function among respondents at
each outcome should be uniform on (0, 1). The statistics of Kolmogorov
and Smirnov (KS), Cramer and von Mises (CM) and Anderson and Darling
(AD) measure deviations. For
[`method_selection()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md)
with a normal outcome, C3 and C4 compare the third and fourth moments of
the residuals with those of the normal distribution. All p-values come
from a parametric bootstrap that repeats the estimation (Pfeffermann and
Sikov, 2011).

**Binary outcomes and counts.** Respondents are grouped by fitted value,
and observed and expected totals are compared (HL; Hosmer and Lemeshow,
1980). For counts and
[`method_exptilt()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md),
`Dispersion` tests the variance of the Poisson model.

**Clusters and `informative = TRUE`.** The bootstrap needs independent
respondents who follow the outcome model in the sample. Otherwise, for
`informative = TRUE` and for binary outcomes and counts with clusters,
the function reports a Wald test of the group totals of the residuals
with the variance of the design (Archer and Lemeshow, 2006). It checks
the expected values only. For continuous outcomes with clusters the
bootstrap ignores the clusters.

**What the tests cannot show.** They have no power against an instrument
that affects response directly. See
[`nmar_diagnostics`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md)
and
[`nmar_sensitivity`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_sensitivity.md).

## References

Archer, K. J., and Lemeshow, S. (2006). Goodness-of-fit test for a
logistic regression model fitted using survey sample data. The Stata
Journal, 6(1), 97–105.
[doi:10.1177/1536867X0600600106](https://doi.org/10.1177/1536867X0600600106)

Hosmer, D. W., and Lemeshow, S. (1980). Goodness of fit tests for the
multiple logistic regression model. Communications in Statistics -
Theory and Methods, 9(10), 1043–1069.
[doi:10.1080/03610928008827941](https://doi.org/10.1080/03610928008827941)

Pfeffermann, D., and Sikov, A. (2011). Imputation and estimation under
nonignorable nonresponse in household surveys with missing covariate
information. Journal of Official Statistics, 27(2), 181–209.

## See also

[`residuals.nmar_result_method`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/predict.nmar_result_method.md)

## Examples

``` r
set.seed(1)
d <- data.frame(x1 = rnorm(500), x2 = rnorm(500))
d$y <- 1 + d$x1 + d$x2 + rnorm(500)
d$y[runif(500) > plogis(1.5 - 0.5 * d$y)] <- NA
fit <- nmar(y ~ x1 + x2 | x2, d, method = method_exptilt())
nmar_gof(fit, B = 100, seed = 1)
#> Goodness of fit of the respondents' model; parametric bootstrap, B = 100 
#> 
#>                KS      CM     AD
#> statistic 0.03812 0.06041 0.4322
#> p.value   0.31680 0.47520 0.3960
```
