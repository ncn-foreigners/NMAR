# Exponential tilting

Combines a response model with a model for the outcome among
respondents. Two versions are available: the efficient score of Morikawa
and Kim (2021) and the mean-score equations of Riddles, Kim and Im
(2016). Use it with
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

## Usage

``` r
method_exptilt(
  score = c("auto", "morikawa", "riddles"),
  link = c("logit", "probit", "cloglog"),
  family = stats::gaussian(),
  expectation = c("auto", "quadrature", "fractional"),
  exact = FALSE,
  bootstrap_reps = NULL,
  informative = FALSE,
  identification = c("instrument", "model"),
  variance = NULL,
  control = list()
)
```

## Arguments

- score:

  `"auto"`, `"morikawa"` or `"riddles"`, see Details.

- link:

  Link of the response model: `"logit"`, `"probit"` or `"cloglog"`.

- family:

  Family of the outcome model, e.g.
  [`gaussian()`](https://rdrr.io/r/stats/family.html),
  [`binomial()`](https://rdrr.io/r/stats/family.html),
  [`poisson()`](https://rdrr.io/r/stats/family.html), `Gamma("log")`,
  `"lognormal"` (a normal model for `log(y)`; the reported mean is that
  of `y`), `"exponential"` (log link) or one made by
  [`nmar_family`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_family.md).
  For a Gamma outcome with strong skewness (shape about 1 or less) the
  coefficient of the outcome in the response model is often poorly
  determined and confidence intervals are too short.

- expectation:

  `"auto"`, `"quadrature"` or `"fractional"`: how the expectations of
  nonrespondents are computed, see Details.

- exact:

  For `"fractional"`: `TRUE` always uses the outcomes of all respondents
  instead of the grid. This takes more time in large samples.

- bootstrap_reps:

  Number of bootstrap samples for the standard error, 0 for none.
  Default: 50 for `"fractional"`; otherwise 0, and the standard error is
  analytic.

- informative:

  Use the survey weights to fit the outcome model? Needed for
  `"riddles"` if the sampling probabilities depend on `y` given the
  covariates, and for bootstrap standard errors with weights.
  `"fractional"` always uses the weights.

- identification:

  `"instrument"`: at least one covariate must stand only left of `|`.
  `"model"`: no instrument is needed, the form of the models identifies
  the mean, see Details.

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
is `NA` for nonrespondents, and on the covariates `b`. The outcome model
contains `a` and `b`. At least one covariate must stand only left of `|`
(instrument), except with `identification = "model"`. All covariates
must be observed for nonrespondents.

**Which score.** Both use the same two models but differ in what they
need the outcome model for:

- `"riddles"`:

  replaces the unknown values of nonrespondents by their expectation
  under the outcome model, tilted by the response model. If the outcome
  model is wrong, so are these values, the response coefficients and the
  mean, however large the sample is.

- `"morikawa"`:

  solves \\\sum (1 - R_i / p_i) g(x_i) = 0\\. If the response model is
  correct, \\1 - R_i / p_i\\ has mean zero for any function \\g\\. The
  outcome model only serves to choose a good \\g\\: a wrong one costs
  precision, but causes no bias. Available for a normal outcome model
  with a logit link.

`"auto"` uses `"morikawa"` where it is available and `"riddles"`
otherwise. Simulated bias of the mean and coverage of 95% intervals (400
samples, n = 2000, normal outcome model):

|                       |               |          |                |          |
|-----------------------|---------------|----------|----------------|----------|
| Errors of respondents | riddles: bias | coverage | morikawa: bias | coverage |
| normal                | 0.002         | 94%      | 0.002          | 95%      |
| right-skewed          | -0.037        | 78%      | 0.003          | 97%      |
| left-skewed           | 0.067         | 60%      | 0.001          | 93%      |

In small samples `"riddles"` can still have the smaller error: with
right-skewed errors and n = 500 its root mean squared error was 0.080
against 0.098. `"morikawa"` had no solution in 1% of these samples.

**Assumptions:**

- The response model is correct. Neither score protects against a wrong
  one.

- Instruments are related to `y`, but do not affect response given `y`
  and `b`.

- For `"riddles"`, the model of the outcome among respondents is
  correct.

**Identification.** Without an instrument the data do not show how `y`
affects response. The instrument can be:

- A covariate that is related to `y`, but does not affect response given
  `y` and `b`. It can be categorical, also with only two categories
  (Beppu and Morikawa, 2024). With a binary instrument that shifts the
  mean of a normal `y` (standard deviation 0.7) by 1, 0.5 or 0.1, the
  equations had no solution in 0%, 1% and 27% of simulated samples of
  500 units.

- A nonlinear term of the covariates in `b`, if the mean of `y` is not
  linear in them (Morikawa and Kim, 2021): `y ~ x1 * x2 | x1 + x2` or
  `y ~ splines::ns(x1, 4) | x1`. No other covariate is needed, but the
  result then rests on the form of the response model: the nonlinear
  term must not affect response. If it is the only instrument, the data
  cannot show whether this is true.

Simulations for `y ~ x1 * x2 | x1 + x2` (100 to 150 samples, n = 2000,
normal errors with standard deviation 0.5; the bias of the respondents'
mean was -0.06 to -0.10):

|  |  |  |  |  |
|----|----|----|----|----|
| x1:x2 in the mean of y | in the log odds of response | no solution | bias | coverage of 95% intervals |
| 0.6 | 0 | 0% | 0.002 | 93% |
| 0.3 | 0 | 0% | 0.003 | 95% |
| 0 | 0 | 41% | -0.059 | 81% |
| 0.6 | -0.2 | 0% | 0.027 | 75% |

[`nmar_diagnostics`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md)
measures the strength of the instruments,
[`nmar_sensitivity`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_sensitivity.md)
shows the effect of an instrument that affects response directly.

**Without an instrument,** `identification = "model"`: the same
covariates can stand on both sides of `|`, as in `y ~ x | x`. The form
of the two models then identifies the effect of `y` on response (Beppu,
Choi, Morikawa and Im, 2026). This works if the expected outcome of
respondents is not a linear function of the covariates in `b`, for
example for counts with a log link or for a binary outcome, with a
continuous covariate. It never works for a normal outcome with a linear
mean, nor for categorical covariates with all their interactions. These
models are errors.

`gamma` maximises the likelihood of the response indicators given the
covariates, for the outcome model fitted to the respondents. The mean
uses expected values of `y` for nonrespondents. `score` is not used.
Beppu et al. solve the mean-score equations of Riddles, Kim and Im
(2016) instead. With correct models both were equally accurate in
simulations (546 samples of 1000 units). They differed if the family of
the outcome was right for the population, but only approximately for
respondents (1500 units, true mean 2.15, mean of respondents 1.44 to
1.51). For counts (46 samples) the median estimate was 2.21 with the
likelihood and 2.84 with the mean-score equations. For a gamma outcome
(59 samples) the mean-score equations had a solution in 41% of the
samples, always below the mean of respondents. The likelihood had a
maximum in 32%, with a median estimate of 1.96.

Use it with care:

- Both models must be correct, also where the data cannot show it. Any
  nonlinear effect of the covariates on response is taken for an effect
  of `y`. Example: counts, 2000 units, log mean linear in `x`, 107 and
  215 samples. The bias was -0.003 with correct models, but -0.12 if a
  small term, 0.1 times the square of `x`, was left out of the response
  model. With response at random it was 0.11, for the mean of
  respondents 0.26.

- Choose the outcome model by its fit to the respondents, for example
  with `AIC(glm(y ~ x, family, data))`, and compare several plausible
  ones.

- Identification is often weak. F measures how much of the expected
  outcome is not linear in the covariates of the response model. If it
  is below 30, there is a warning. If the likelihood has no maximum, the
  estimate is `NA`.
  [`nmar_weak_ci`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_weak_ci.md)
  gives confidence intervals that are valid for any strength, also
  without an estimate.

- [`nmar_index`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_index.md)
  needs neither an instrument nor such a form of the models. It shows
  the mean for given strengths of the dependence.

Coverage of 95% intervals of the mean for correct models, with the
number of samples (count, gamma, exponential and binary outcomes, 500 to
2000 units):

|  |  |  |
|----|----|----|
| F | usual interval | [`nmar_weak_ci()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_weak_ci.md) |
| no maximum | none | 97% (108) |
| below 10 | 93% (1442) | 99% (822) |
| 10 to 30 | 93% (606) | 99% (345) |
| above 30 | 91% (871) | 99% (595) |

For binary outcomes the usual interval covered the mean in 88 to 90%
only.

**Expectations of nonrespondents** for `"riddles"`:

- `"quadrature"`:

  integrals over the outcome model.

- `"fractional"`:

  weighted means over the outcomes of respondents, as in the paper. The
  outcome model gives only the fractional weights. The reported mean is
  the mean of respondents weighted by the inverse response
  probabilities. The paper has no survey weights; they are an addition
  of this package. The fractional weight of a respondent's outcome is
  proportional to the survey weight of this respondent, and the sums
  over respondents in its denominator are weighted too.

The default is `"fractional"` for the families `"lognormal"` and
`"exponential"` and `"quadrature"` otherwise. For skewed outcomes the
integral may not exist: for a log-normal outcome whenever response falls
with the outcome. The estimates with `"quadrature"` are then `NA`.

**Large samples.** With `"fractional"` every nonrespondent needs sums
over all respondents. If the numbers of nonrespondents and of distinct
outcomes multiply to more than one million, and in bootstrap samples,
the outcomes are replaced by a grid of points. This approximation is an
addition of this package and not part of Riddles, Kim and Im (2016).
Every outcome is shared between its four nearest points by cubic
interpolation, which keeps the total weight and the first three moments.
For a normal outcome the step is 1/15 of the residual standard deviation
of the outcome model; for skewed outcomes the points are denser at small
values. In 144 simulated samples of 3000 units this changed the mean by
at most 0.00002 standard deviations of the outcome. The interpolation is
not accurate for nonrespondents very far from the outcomes of
respondents (about 20 residual standard deviations). The method checks
this at the solution and then uses a finer grid or all outcomes.
`diagnostics$grid_points` of the result has the number of points.
Formulas:
[`vignette("exptilt_theory", package = "NMAR")`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/articles/exptilt_theory.md).

**Standard errors** are analytic and include the estimation of both
models. For `"fractional"` they come from a bootstrap of the whole
estimation. For survey designs it uses the replicate weights of the
package svrep. Means are divided by the sum of the weights.

**Weights.** With `"quadrature"` the reported mean uses expected values
of `y` for nonrespondents.
[`weights()`](https://rdrr.io/r/stats/weights.html) gives the sampling
weights divided by the response probabilities, for other statistics. The
mean of `y` with these weights is also consistent, but not the same
number: in one sample of 600 units 1.03 against the reported 1.04, with
a standard error of 0.08.

## References

Beppu, K., Choi, J., Morikawa, K., and Im, J. (2026). Identifying
enhanced generalized linear model estimation with nonignorable missing
outcomes. Journal of the Royal Statistical Society Series A: Statistics
in Society, 189(3), 1546–1568.
[doi:10.1093/jrsssa/qnaf129](https://doi.org/10.1093/jrsssa/qnaf129)

Beppu, K., and Morikawa, K. (2024). Verifiable identification condition
for nonignorable nonresponse data with categorical instrumental
variables. Statistical Theory and Related Fields, 8(1), 40–50.
[doi:10.1080/24754269.2023.2300407](https://doi.org/10.1080/24754269.2023.2300407)

Morikawa, K., and Kim, J. K. (2021). Semiparametric optimal estimation
with nonignorable nonresponse data. The Annals of Statistics, 49(5),
2991–3014. [doi:10.1214/21-AOS2070](https://doi.org/10.1214/21-AOS2070)

Riddles, M. K., Kim, J. K., and Im, J. (2016). A
propensity-score-adjustment method for nonignorable nonresponse. Journal
of Survey Statistics and Methodology, 4(2), 215–245.
[doi:10.1093/jssam/smv047](https://doi.org/10.1093/jssam/smv047)

## See also

[`method_calib`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_calib.md),
[`method_selection`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md),
[`method_semiparametric`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_semiparametric.md),
[`method_exptilt_categorical`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt_categorical.md)

Tools for the result:
[`nmar_diagnostics`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md),
[`nmar_weak_ci`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_weak_ci.md),
[`nmar_sensitivity`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_sensitivity.md),
[`nmar_bias`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_bias.md),
[`nmar_gof`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_gof.md),
[`nmar_select`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_select.md),
[`nmar_impute`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_impute.md),
[`nmar_replicate`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_replicate.md),
[`nmar_boot`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_boot.md)

## Examples

``` r
set.seed(1)
x1 <- rnorm(1000)
x2 <- rnorm(1000)
y <- 1 + x1 + x2 + rnorm(1000)
y[runif(1000) > plogis(1.5 - 0.5 * y)] <- NA
d <- data.frame(y, x1, x2)
nmar(y ~ x1 + x2 | x2, d, method = method_exptilt())
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, Morikawa-Kim score
#> Response model: logit, y + x2
#> Instruments: x1
#> Respondents: 681 of 1000
#> Mean of respondents: 0.521768
#> Mean of y: 1.002497 (se 0.068372, 95% CI: 0.868490, 1.136505)
nmar(y ~ x1 + x2 | x2, d, method = method_exptilt(score = "riddles"))
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, Riddles-Kim-Im score
#> Response model: logit, y + x2
#> Instruments: x1
#> Respondents: 681 of 1000
#> Mean of respondents: 0.521768
#> Mean of y: 1.015979 (se 0.069711, 95% CI: 0.879347, 1.152610)

# a log-normal outcome: expectations over the outcomes of respondents, bootstrap
d$income <- exp(0.5 + 0.3 * x1 + 0.5 * x2 + rnorm(1000, sd = 0.4))
d$income[runif(1000) > plogis(1.5 - 0.4 * d$income)] <- NA
nmar(income ~ x1 + x2 | x2, d,
     method = method_exptilt(family = "lognormal", bootstrap_reps = 10))
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, Riddles-Kim-Im score, fractional weights
#> Response model: logit, income + x2
#> Instruments: x1
#> Respondents: 653 of 1000
#> Mean of respondents: 1.719591
#> Mean of income: 2.032419 (se 0.073620, 95% CI: 1.888126, 2.176711)

# the mean of y is not linear in x2: x2^2 as the instrument
d$y <- 1 + x2 + 0.8 * x2^2 + rnorm(1000)
d$y[runif(1000) > plogis(1.5 - 0.5 * d$y)] <- NA
nmar(y ~ poly(x2, 2) | x2, d, method = method_exptilt())
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, Morikawa-Kim score
#> Response model: logit, y + x2
#> Instruments: poly(x2, 2)
#> Respondents: 649 of 1000
#> Mean of respondents: 1.333456
#> Mean of y: 1.796429 (se 0.065655, 95% CI: 1.667747, 1.925111)

# a count and no instrument: identified by the log link
d$visits <- rpois(1000, exp(0.5 + 0.8 * x1))
d$visits[runif(1000) > plogis(2 - 0.4 * d$visits)] <- NA
fit <- nmar(visits ~ x1 | x1, d,
            method = method_exptilt(family = poisson(), identification = "model"))
#> Warning: Weak identification: E(y | x) is almost linear in the covariates of the response model (F = 13). The estimate is unstable. Use the intervals of nmar_weak_ci().
fit
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, maximum likelihood
#> Response model: logit, visits + x1
#> Identified by the form of the models, F = 13 (see nmar_weak_ci())
#> Respondents: 737 of 1000
#> Mean of respondents: 1.594301
#> Mean of visits: 2.276587 (se 0.142208, 95% CI: 1.997864, 2.555309)
nmar_weak_ci(fit)
#> Identification-robust 95% confidence sets (Anderson-Rubin)
#> 
#> Outcome model and response model together
#> F of the outcome model = 13.3
#> 
#>                      robust                     Wald
#> gamma_y     (-0.5376, -0.143)              (-0.5263, -0.1422)
#> mean        (1.949, 2.663)                 (1.998, 2.555)
#> 
#> Test of gamma_y = 0: AR = 10.9, df = 1, p = 0.00096
```
