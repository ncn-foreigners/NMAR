# Confidence intervals that are valid with weak instruments

The usual intervals of the mean and of the effect of the outcome on
response need instruments that predict the outcome well. The sets of
this function are valid whatever their strength (test of Anderson and
Rubin, 1949). With weak instruments they are wide or unbounded, which is
the correct answer then.

## Usage

``` r
nmar_weak_ci(
  object,
  level = 0.95,
  type = c("projection", "subset"),
  min_ess = 30,
  range = NULL,
  assume = c("response", "shadow", "outcome")
)

# S3 method for class 'nmar_weak_ci'
plot(
  x,
  xlab = expression(gamma[y]),
  ylab = "AR statistic",
  ylim = NULL,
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
  [`method_selection`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md)
  (not `"heckman"`), with or without a solution. If the method uses no
  totals, those of the sample are taken.

- level:

  Confidence level.

- type:

  Critical value for the mean, see Details.

- min_ess:

  Smallest effective number of respondents, for `assume = "response"`.

- range:

  Optional lower and upper bound of \\\gamma_y\\. The level then holds
  if the true value lies between them.

- assume:

  `"response"`: the response model of the fit; `"outcome"`: also its
  outcome model; `"shadow"`: see Details. For the latter only `level` is
  used, and there is no set for \\\gamma_y\\.

- x:

  Object made by `nmar_weak_ci()`.

- xlab, ylab, ylim:

  Labels and limits of the axes.

- col:

  Color.

- ...:

  Further arguments of
  [`plot.default`](https://rdrr.io/r/graphics/plot.default.html).

## Value

Object of class `"nmar_weak_ci"`: `mean` and `gamma_y` (matrices with
one row per interval), `estimate` and `wald` (estimates and usual
intervals of the fit), `test0` (test that the outcome does not affect
response), `test_fit` (the test at the estimate of the fit), `min_AR`,
`df`, `limits` (range searched), `curve` and `first_stage`. With
`assume = "shadow"`: `mean`, `estimate`, `se`, `relevance` (test that
the instruments are unrelated to the outcome), `reset` and `curve`.

## Details

**Set for the effect of the outcome.** For each value of the coefficient
\\\gamma_y\\ of the outcome in the response model, the other
coefficients are solved from the totals of the response covariates. The
\\L\\ other totals are then compared with their estimates. The set
contains the values that this test does not reject. It uses no outcome
model and no point estimate, so it is available also if
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
found no solution.

**Set for the mean.** `type = "projection"` uses the critical value of
\\\chi^2\_{L+1}\\. It is always valid but conservative.
`type = "subset"` uses \\\chi^2_L\\, which is exact for large samples
and strong instruments. For weak ones it is proved for linear models
only (Guggenberger et al., 2012), here there is only evidence from
simulations.

**Assumptions.** The response model is correct, including the link and
the instruments. Weak instruments are covered, wrong ones are not: see
[`nmar_sensitivity`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_sensitivity.md)
for these.

**Other assumption, `assume = "shadow"`.** There is no model for the
response probabilities. Instead the expected values of the instruments
in the population are linear in the outcome and the response covariates
(Nakano and Hoshino, 2026, for one instrument and no covariates).
Instruments must still not affect response given the outcome and these
covariates. The set is often shorter, because the linear relation is
extrapolated to all values of the outcome. The linear relation is tested
among respondents (`reset`).

**With the outcome model, `assume = "outcome"`,** for
[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md).
For each value of \\\gamma_y\\ the outcome model of respondents and the
response model give the response probability of every unit given its
covariates. The set contains the values for which these probabilities
agree with the units that responded. Both models must be correct, but no
instrument is needed, and no total. This is the default for results with
`identification = "model"`. The test always has one degree of freedom.
In simulations with 500 and 2000 units and count, gamma, exponential and
binary outcomes, the test accepted the true \\\gamma_y\\ in 92–98% of
samples (300 for each of 48 cases), also if the covariate was not
related to the outcome. For skewed outcomes the upper end of the mean is
often infinite: a gamma distribution allows very large values of
nonrespondents, unless `range` excludes a response probability that
falls with the outcome.

**Simulations.** With 1000 units, 60% response and 400 samples for each
case, the 95% sets covered the true mean and the true coefficient in
94–99% of the samples, for strong, weak and useless instruments. The
usual interval of the mean covered it in 94% with strong or weak
instruments, but in 76% if the instrument was not related to the outcome
(samples without a solution left out).

**Range.** With a very strong effect of the outcome a few respondents
carry all the weight, and no large-sample test is reliable. The search
ends where the effective number of respondents falls below `min_ess`, or
with `assume = "outcome"` where the expected mean of nonrespondents
leaves the range of the data by more than its width. If the set reaches
this limit, its end is reported as infinite. If the set has separate
pieces and some values can be excluded from subject knowledge, give
`range`. \\\gamma_y\\ times the standard deviation of the outcome is the
change of the linear predictor per standard deviation.

**Several extra totals.** The test then also has power against a wrong
response model. An empty set means that no value of \\\gamma_y\\ fits
the totals. A very short one can have the same reason, so read it
together with the J test of
[`nmar_diagnostics`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md).

**Estimate outside the set.**
[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
and
[`method_selection`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md)
use an outcome model, the set does not. With weak instruments their
estimate depends mostly on the form of this model. If the estimate lies
outside the set, the two sources of information contradict each other:
an instrument affects response directly, or one of the models has a
wrong form. The result says so, and `test_fit` is the test. With correct
models this happened in 2% of 240 simulated samples.

**Plot.** [`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows
the test statistic for each value of \\\gamma_y\\, or of the mean with
`assume = "shadow"`, and the critical value (dashed). The set, drawn as
a thick line, is where the curve is below the critical value.

## References

Anderson, T. W., and Rubin, H. (1949). Estimation of the parameters of a
single equation in a complete system of stochastic equations. The Annals
of Mathematical Statistics, 20(1), 46–63.
[doi:10.1214/aoms/1177730090](https://doi.org/10.1214/aoms/1177730090)

Bücker, M. (2026). The price of a weak shadow variable: inference under
nonignorable missingness as relevance vanishes. arXiv:2610.14695.

Guggenberger, P., Kleibergen, F., Mavroeidis, S., and Chen, L. (2012).
On the asymptotic sizes of subset Anderson-Rubin and Lagrange multiplier
tests in linear instrumental variables regression. Econometrica, 80(6),
2649–2666. [doi:10.3982/ECTA8953](https://doi.org/10.3982/ECTA8953)

Nakano, R., and Hoshino, T. (2026). Identification-robust inference for
a propensity-free mean under nonignorable nonresponse. Manuscript,
replication code
[doi:10.5281/zenodo.21448636](https://doi.org/10.5281/zenodo.21448636) .

Stock, J. H., and Wright, J. H. (2000). GMM with weak identification.
Econometrica, 68(5), 1055–1096.
[doi:10.1111/1468-0262.00151](https://doi.org/10.1111/1468-0262.00151)

## See also

[`nmar_diagnostics`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md)
for the strength of the instruments

## Examples

``` r
# A weak instrument: age hardly predicts y
set.seed(1)
d <- data.frame(age = runif(1000, 25, 64), size = 1 + rpois(1000, 1.5))
d$y <- 7 + 0.005 * d$age - 0.1 * d$size + rnorm(1000, 0, 0.4)
d$y[runif(1000) > plogis(6.3 - 0.8 * d$y + 0.1 * d$size)] <- NA
fit <- nmar(y ~ age + size | size, d, method = method_calib())
s <- nmar_weak_ci(fit)
s
#> Identification-robust 95% confidence sets (Anderson-Rubin)
#> 
#> Known totals outside the response model (1): age
#> First-stage F = 4.38
#> 
#>                      robust                     Wald
#> gamma_y     (-Inf, 1.336)                  (-6.08, 1.336)
#> mean        (6.786, Inf)                   (6.9, 7.206)
#> 
#> Test of gamma_y = 0: AR = 1.68, df = 1, p = 0.19
#> Infinite end point: not rejected up to the limit of the search, gamma_y in (-34.8, 11.3),
#> beyond which fewer than 30 effective respondents remain.
plot(s)
```
