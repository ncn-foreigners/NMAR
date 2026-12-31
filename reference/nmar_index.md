# Indices of nonignorable nonresponse without an instrument

Shows how far the mean of respondents can be from the population mean if
response depends on the outcome. No instrument is needed: the result is
a range of values for a given strength `phi` of this dependence, not one
estimate. The indices are SMUB and SMAB of Little, West, Boonstra and Hu
(2020) and, for binary outcomes, MUBP of Andridge, West, Little,
Boonstra and Alvarado-Leiton (2019).

## Usage

``` r
nmar_index(
  formula,
  data,
  phi = c(0, 0.5, 1),
  family = NULL,
  totals = NULL,
  level = 0.95,
  weights = NULL,
  counts = NULL
)
```

## Arguments

- formula:

  `y ~ x1 + x2`. The outcome is `NA` for nonrespondents.

- data:

  Data frame, or design of the `survey` package.

- phi:

  Values of \\\phi\\, at most 1.

- family:

  `"gaussian"` or `"binomial"`. Default: `"binomial"` if the outcome is
  0/1 or logical.

- totals:

  Population totals of the covariates, as in
  [`method_calib`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_calib.md),
  if they are not to be estimated from the sample. The data can then
  consist of respondents only.

- level:

  Level of the confidence intervals.

- weights, counts:

  As in
  [`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

## Value

Object of class `"nmar_index"`, a list with `table` (one row for each
`phi`: mean, bias, `smub` and `smab` with standard errors, and the
interval of the mean), `r` (correlation of the outcome and the proxy),
`respondents` (their mean) and `range`.

## Details

**Model.** The covariates are combined into the proxy \\X\\, the
prediction of the outcome from a linear regression among respondents,
scaled to the standard deviation of \\y\\. Response depends on \\(1 -
\phi) X + \phi y\\ through any function. \\(X, y)\\ is normal, with
different parameters for respondents and nonrespondents. The data say
nothing about \\\phi\\:

- \\\phi = 0\\: response depends on the covariates only (response at
  random);

- \\\phi = 0.5\\: on both equally, the value that the authors propose
  for one index;

- \\\phi = 1\\: on the outcome only. All covariates are then
  instruments, the assumption of `nmar(y ~ x1 + x2 | 1)`.

Let \\d\\ be the mean of respondents minus the mean predicted for the
population, and \\r\\ the correlation of the outcome and the proxy among
respondents. The bias of the respondents' mean is \\d\\, \\d / r\\ and
\\d / r^2\\ for \\\phi\\ = 0, 0.5 and 1.

**Indices.** `bias` is this bias, `smub` is the bias divided by the
standard deviation of the outcome among respondents, and `smab` the part
of `smub` that remains after adjustment for the covariates, `smub` minus
its value at \\\phi = 0\\.

**Binary outcomes.** With `family = "binomial"` the model holds for a
latent normal variable, and the proxy comes from a probit regression.
`bias` is the index MUBP. It also needs the variance of the proxy among
nonrespondents. If only population totals are known, it is taken to be
that of respondents.

**Limits.**

- The covariates must predict the outcome. In the application of the
  authors the range contained the true bias for most variables with \\r
  \> 0.4\\ (0.3 for binary ones) and for few others.

- The range \\0 \le \phi \le 1\\ leaves out response that depends on the
  proxy and on the outcome in opposite directions. `phi = -Inf`,
  response depends on their difference, is the extreme case of this.

- The index is close to zero if respondents and the population have the
  same covariate means, also if response depends on the outcome.
  Covariates used for calibration or post-stratification of the weights
  therefore do not help.

- A covariate that affects response beyond the proxy and the outcome is
  not in the model. If there is an instrument, use
  [`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
  and
  [`nmar_sensitivity`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_sensitivity.md),
  which allow for such covariates.

- With many covariates and few respondents \\r\\ is too large and the
  range too narrow.

**Standard errors** are analytic and include the estimation of the
regression. They treat `phi` as known. The papers use Bayesian intervals
and no survey weights; the weights and these standard errors are
additions of this package. `range` is the union of the intervals over
the values of `phi`.

## References

Andridge, R. R., and Little, R. J. A. (2011). Proxy pattern-mixture
analysis for survey nonresponse. Journal of Official Statistics, 27(2),
153–180.

Andridge, R. R., West, B. T., Little, R. J. A., Boonstra, P. S., and
Alvarado-Leiton, F. (2019). Indices of non-ignorable selection bias for
proportions estimated from non-probability samples. Journal of the Royal
Statistical Society Series C, 68(5), 1465–1483.
[doi:10.1111/rssc.12371](https://doi.org/10.1111/rssc.12371)

Little, R. J. A., West, B. T., Boonstra, P. S., and Hu, J. (2020).
Measures of the degree of departure from ignorable sample selection.
Journal of Survey Statistics and Methodology, 8(5), 932–964.
[doi:10.1093/jssam/smz023](https://doi.org/10.1093/jssam/smz023)

## See also

[`nmar_sensitivity`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_sensitivity.md)
for results of
[`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
with an instrument;
[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md),
section on models without an instrument

## Examples

``` r
set.seed(1)
d <- data.frame(x1 = rnorm(1000), x2 = rnorm(1000))
y <- 1 + d$x1 + 0.5 * d$x2 + rnorm(1000)
d$y <- ifelse(runif(1000) < plogis(1.5 - 0.5 * y), y, NA)
mean(y)
#> [1] 0.9955299
nmar_index(y ~ x1 + x2, d)
#> Indices of nonignorable nonresponse, normal proxy pattern-mixture model
#> 
#> Outcome: y
#> Respondents: 700 of 1000, their mean 0.6265
#> Correlation of the outcome and its proxy: 0.74
#> 
#>  phi   mean  lower  upper    bias    SMUB    SMAB
#>  0.0 0.8253 0.7213 0.9292 -0.1988 -0.1320  0.0000
#>  0.5 0.8967 0.7892 1.0043 -0.2703 -0.1794 -0.0475
#>  1.0 0.9939 0.8753 1.1125 -0.3674 -0.2439 -0.1120
#> 
#> phi: response depends on the covariates only (0), equally on both (0.5), on the outcome only (1)
#> Union of the 95% intervals: 0.7213 to 1.1125

# share of y > 1
d$high <- as.numeric(d$y > 1)
nmar_index(high ~ x1 + x2, d)
#> Indices of nonignorable nonresponse, probit proxy pattern-mixture model
#> 
#> Outcome: high
#> Respondents: 700 of 1000, their mean 0.4257
#> Correlation of the outcome and its proxy: 0.75
#> 
#>  phi   mean  lower  upper    MUBP
#>  0.0 0.4787 0.4438 0.5136 -0.0530
#>  0.5 0.4954 0.4609 0.5300 -0.0697
#>  1.0 0.5159 0.4806 0.5512 -0.0902
#> 
#> phi: response depends on the covariates only (0), equally on both (0.5), on the outcome only (1)
#> Union of the 95% intervals: 0.4438 to 0.5512
```
