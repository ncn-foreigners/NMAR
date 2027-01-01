# Multiple Bias Calibration

``` r

library(NMAR)
```

[`method_multibc()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_multibc.md)
combines several response models (Cho, Kim and Qiu, 2025). It is for the
case that you do not know which of them is right, and have a small
**validation sample** without nonresponse, for example a random part of
the sample in which everybody answered in the end.

## Method

Let \pi_k(x, y) be the response probability in model k. Respondents get
positive weights p_i with the sum 1 that maximize an empirical
likelihood and satisfy

\sum_i p_i\\ a_i = \bar a, \qquad \sum_i p_i\\ \pi_k(x_i, y_i) = W \quad
\text{for every } k.

- The first condition reproduces the sample means of the covariates `a`.
- The second condition assumes that all models have the same mean
  response rate W. A wrong model does not have the right rate by itself,
  so the intercept of every model is shifted until it has. This needs
  the distribution of the outcome in the population: a normal linear
  model, fitted to the validation sample.

The estimate is \sum_i p_i y_i.

## Formula and models

- The formula is `y ~ a`, without `|`. `y` is `NA` for nonrespondents.
- `response` is a list of one-sided formulas. Models with the outcome,
  such as `~ y + x1`, are estimated by calibration to `a`, so `a` needs
  a covariate that is not in the model (instrument). A model without the
  outcome, such as `~ x1 + x2`, means response at random.
- `validation` is a data frame with the outcome and all covariates. It
  has no missing values.
- `outcome` gives the covariates of the outcome model; by default they
  are those of the formula.

## Example

The data are those of the vignette *Exponential Tilting*. Response
depends on the outcome and on `x1`. The true mean is 1. The validation
sample has 200 units from the same population.

``` r

set.seed(1)
n <- 1500
x1 <- rnorm(n)
x2 <- rnorm(n)
y <- 1 + 0.5 * x1 + 0.8 * x2 + rnorm(n, sd = 0.8)
observed <- runif(n) < plogis(0.9 + 0.3 * x1 - 0.5 * y)
dat <- data.frame(y = ifelse(observed, y, NA), x1, x2)

set.seed(11)
validation <- data.frame(x1 = rnorm(200), x2 = rnorm(200))
validation$y <- 1 + 0.5 * validation$x1 + 0.8 * validation$x2 + rnorm(200, sd = 0.8)
```

We do not know whether `x1` or `x2` affects response, or whether
response depends on the outcome at all:

``` r

models <- list(instrument_x2 = ~ y + x1, instrument_x1 = ~ y + x2, at_random = ~ x1 + x2)

set.seed(2)
fit <- nmar(y ~ x1 + x2, data = dat,
            method = method_multibc(response = models, validation = validation,
                                    bootstrap_reps = 100))
summary(fit)
#> NMAR Result
#> ------------
#> Estimator: multiple bias calibration
#> Respondents: 915 of 1500
#> Mean of respondents: 0.771979
#> Mean of y: 1.055505 (se 0.057914, 95% CI: 0.941995, 1.169014)
#> Response models:
#>   instrument_x2: y + x1 (logit)
#>   instrument_x1: y + x2 (logit)
#>   at_random: x1 + x2 (logit)
#> 
#> Response models:
#>                             Estimate
#> instrument_x2: (Intercept)  0.935850
#> instrument_x2: y           -0.453733
#> instrument_x2: x1           0.274257
#> instrument_x1: (Intercept)  0.409084
#> instrument_x1: y            0.063990
#> instrument_x1: x2          -0.431730
#> at_random: (Intercept)      0.464535
#> at_random: x1               0.051513
#> at_random: x2              -0.373017
```

The first model is the correct one. Each of the models alone:

``` r

sapply(models, function(m) {
  one <- method_multibc(response = m, validation = validation, bootstrap_reps = 0)
  nmar(y ~ x1 + x2, data = dat, method = one)$y_hat
})
#> instrument_x2 instrument_x1     at_random 
#>     1.0043208     0.8734390     0.8894113
```

Standard errors come from a bootstrap of all steps. Use
[`set.seed()`](https://rdrr.io/r/base/Random.html) to reproduce them,
and several hundred samples in an analysis. The default is 200. In 160
simulated samples of these data, with 50 bootstrap samples each, the 95%
intervals covered the true mean in 96%.

## What the estimate rests on

With one response model the validation sample hardly matters. With two
or more, the estimate rests mainly on the validation sample. Bias and
standard deviation of the estimate in 300 simulated samples of the data
above:

| Validation sample | correct model only | all three models | the two wrong models |
|----|---:|---:|---:|
| 50 units | 0.003 (0.042) | -0.004 (0.120) | -0.005 (0.119) |
| 200 units | 0.003 (0.042) | 0.002 (0.059) | 0.000 (0.059) |
| 1000 units | 0.003 (0.042) | 0.001 (0.036) | -0.001 (0.036) |
| 200 units, mean of `y` too high by 0.2 | 0.010 (0.043) | **0.199** (0.060) | **0.195** (0.064) |
| respondents among 200 units | -0.001 (0.041) | **-0.119** (0.084) | **-0.119** (0.082) |

The mean of respondents had a bias of -0.23. The mean of 200 validation
units alone had a standard deviation of 0.084.

- **With a good validation sample** there was no bias even if all
  response models were wrong, and the estimate was more precise than the
  mean of the validation sample.
- **With a bad one** the error goes into the estimate, also if the
  correct response model is in the list. A follow-up with its own
  nonresponse is a bad validation sample.
- Against one correct model, several models cost precision if the
  validation sample is small.

So use the method if you trust the validation sample more than any
single response model. Without a validation sample use
[`method_multirobust()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_multirobust.md),
or compare several models with `method = "calib"`.

## Limits

- Units must be independent: weights and survey designs are not
  supported.
- The covariates must be known for all units.
- The outcome should be continuous, because the outcome model is normal.
- [`weights()`](https://rdrr.io/r/stats/weights.html) gives the weights
  p_i.
  [`nmar_diagnostics()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md)
  and the other tools do not work with this method. Check the instrument
  of each model with `method = "calib"`.

## Reference

Cho, S., Kim, J. K., and Qiu, Y. (2025). Multiple bias calibration for
valid statistical inference under nonignorable nonresponse. Biometrics,
81(2), ujaf044. <https://doi.org/10.1093/biomtc/ujaf044>
