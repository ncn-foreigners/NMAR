# Exponential tilting engine with analytic standard errors

Combines a response model with a model for the outcome among
respondents. Two versions are available: the efficient score of Morikawa
and Kim (2021) and the mean-score equations of Riddles, Kim and Im
(2016). Use it with
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

## Usage

``` r
tilt_engine(
  score = c("auto", "morikawa", "riddles"),
  link = c("logit", "probit", "cloglog"),
  family = stats::gaussian(),
  informative = FALSE,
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
  [`poisson()`](https://rdrr.io/r/stats/family.html), `Gamma("log")` or
  one made by
  [`nmar_family`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_family.md).
  For a Gamma outcome with strong skewness (shape about 1 or less) the
  coefficient of the outcome in the response model is often poorly
  determined and confidence intervals are too short.

- informative:

  Use the survey weights to fit the outcome model? Needed for
  `"riddles"` if the sampling probabilities depend on `y` given the
  covariates.

- variance:

  For data frames: `"superpopulation"` (default) or `"finite"`. Survey
  designs use the design.

- control:

  List with any of `maxit` (iterations, default 100), `tol` (tolerance,
  default 1e-10, at most 1e-8) and `n_gh`, `n_gl` (points of the
  numerical integration).

## Value

An engine object for
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

## Details

**Formula:** `y ~ a | b`. The response probability depends on `y`, which
is `NA` for nonrespondents, and on the covariates `b`. The outcome model
contains `a` and `b`. At least one covariate must stand only left of `|`
(instrument). All covariates must be observed for nonrespondents.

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

Standard errors are analytic and include the estimation of both models.
Means are divided by the sum of the weights.

**Weights.** The reported mean uses expected values of `y` for
nonrespondents. [`weights()`](https://rdrr.io/r/stats/weights.html)
gives the sampling weights divided by the response probabilities, for
other statistics. The mean of `y` with these weights is also consistent,
but not the same number: in one sample of 600 units 1.03 against the
reported 1.04, with a standard error of 0.08.

## References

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

[`calib_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/calib_engine.md),
[`selection_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/selection_engine.md),
and
[`exptilt_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/exptilt_engine.md)
for the earlier implementation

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
nmar(y ~ x1 + x2 | x2, d, engine = tilt_engine())
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, Morikawa-Kim score
#> Response model: logit, y + x2
#> Instruments: x1
#> Respondents: 681 of 1000
#> Mean of respondents: 0.521768
#> Mean of y: 1.002497 (se 0.068372, 95% CI: 0.868490, 1.136505)
nmar(y ~ x1 + x2 | x2, d, engine = tilt_engine(score = "riddles"))
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, Riddles-Kim-Im score
#> Response model: logit, y + x2
#> Instruments: x1
#> Respondents: 681 of 1000
#> Mean of respondents: 0.521768
#> Mean of y: 1.015979 (se 0.069711, 95% CI: 0.879347, 1.152610)

# the mean of y is not linear in x2: x2^2 as the instrument
d$y <- 1 + x2 + 0.8 * x2^2 + rnorm(1000)
d$y[runif(1000) > plogis(1.5 - 0.5 * d$y)] <- NA
nmar(y ~ poly(x2, 2) | x2, d, engine = tilt_engine())
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, Morikawa-Kim score
#> Response model: logit, y + x2
#> Instruments: poly(x2, 2)
#> Respondents: 643 of 1000
#> Mean of respondents: 1.322295
#> Mean of y: 1.830161 (se 0.066983, 95% CI: 1.698876, 1.961445)
```
