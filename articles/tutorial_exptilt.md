# Exponential Tilting

``` r

library(NMAR)
```

`method = "exptilt"` estimates a mean when response depends on the
outcome itself. It combines

- a **response model**: the probability of response depends on the
  outcome and on some covariates,
- an **outcome model** for the respondents, for example a normal linear
  regression.

Together they give the distribution of the outcome for nonrespondents:
it is the respondents’ distribution, tilted by the response model. The
equations are in the vignette *Exponential Tilting Theory*.

The covariates must be known for all nonrespondents. If only totals are
known, use `method = "calib"`.

## Formula

`y ~ a | b`

- `y` is the outcome, `NA` for nonrespondents.
- `a`, left of `|`: covariates of the outcome model.
- `b`, right of `|`: covariates of the response model. They enter the
  outcome model too. The outcome is always in the response model; you
  can write it, `y ~ a | y + b`.
- **Instrument**: at least one covariate must stand only left of `|`. It
  is related to `y`, but does not affect response given `y` and `b`.
  Without it the effect of `y` on response cannot be estimated.

## First example

The data `riddles_case1` are simulated as in Riddles, Kim and Im (2016).
Response depends only on the outcome, and `x` is the instrument. The
column `y_true` has the values of all units.

``` r

head(riddles_case1)
#>            x          y     y_true delta
#> 1 0.45763402 -1.7736289 -1.7736289     1
#> 2 0.51906283         NA -0.4653327     0
#> 3 0.46298539         NA -0.5328213     0
#> 4 1.59425312         NA -0.7447774     0
#> 5 1.33728505  0.6900794  0.6900794     1
#> 6 0.07122291  0.7444041  0.7444041     1

fit <- nmar(y ~ x, data = riddles_case1, method = "exptilt")
summary(fit)
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, Morikawa-Kim score
#> Response model: logit, y
#> Instruments: x
#> Respondents: 368 of 500
#> Mean of respondents: -1.071569
#> Mean of y: -1.001803 (se 0.067356, 95% CI: -1.133818, -0.869788)
#> 
#> Response model:
#>              Estimate Std. Error   z value Pr(>|z|)
#> (Intercept)  0.859845   0.148657  5.784069 0.000000
#> y           -0.176190   0.129215 -1.363543 0.172711

c(all_units = mean(riddles_case1$y_true),
  respondents = mean(riddles_case1$y, na.rm = TRUE),
  exptilt = fit$y_hat)
#>   all_units respondents     exptilt 
#>   -1.010526   -1.071569   -1.001803
```

## Covariates in the response model

Here response depends on the outcome and on `x1`, and `x2` is the
instrument. The true mean is 1.

``` r

set.seed(1)
n <- 1500
x1 <- rnorm(n)
x2 <- rnorm(n)
y <- 1 + 0.5 * x1 + 0.8 * x2 + rnorm(n, sd = 0.8)
observed <- runif(n) < plogis(0.9 + 0.3 * x1 - 0.5 * y)
dat <- data.frame(y = ifelse(observed, y, NA), x1, x2, w = runif(n, 1, 3))

fit <- nmar(y ~ x2 | x1, data = dat, method = "exptilt")
fit
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, Morikawa-Kim score
#> Response model: logit, y + x1
#> Instruments: x2
#> Respondents: 915 of 1500
#> Mean of respondents: 0.771979
#> Mean of y: 1.002682 (se 0.042159, 95% CI: 0.920051, 1.085312)
coef(fit)
#> (Intercept)           y          x1 
#>   0.9338144  -0.4520102   0.2934464
confint(fit)
#>       2.5 %   97.5 %
#> y 0.9200514 1.085312
```

[`nmar_diagnostics()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md)
shows whether the instrument is strong enough,
[`nmar_gof()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_gof.md)
whether the outcome model fits the respondents:

``` r

nmar_diagnostics(fit)
#> Diagnostics for the response model
#> 
#> First-stage F for the excluded covariates (x2):
#>   F(1, 912) = 658, partial correlation with y 0.723
#> Weights w/p: smallest p 0.293, largest share of the total 0.00227, effective sample size 873 of 915
nmar_gof(fit)
#> Goodness of fit of the respondents' model; parametric bootstrap, B = 500 
#> 
#>                KS     CM     AD
#> statistic 0.01503 0.0292 0.2171
#> p.value   0.92610 0.8762 0.8782
```

## Options

Options are given with
[`method_exptilt()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md).

**Score.** `"morikawa"` (Morikawa and Kim, 2021) is the default for a
normal outcome and a logit link. The response model must be correct, but
a wrong outcome model only costs precision. `"riddles"` (Riddles, Kim
and Im, 2016) is used for other outcomes and links and needs both models
to be correct.

``` r

nmar(y ~ x2 | x1, data = dat, method = method_exptilt(score = "riddles"))
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, Riddles-Kim-Im score
#> Response model: logit, y + x1
#> Instruments: x2
#> Respondents: 915 of 1500
#> Mean of respondents: 0.771979
#> Mean of y: 1.002912 (se 0.042233, 95% CI: 0.920137, 1.085686)
```

**Other outcomes.** `family` gives the outcome model:
[`binomial()`](https://rdrr.io/r/stats/family.html),
[`poisson()`](https://rdrr.io/r/stats/family.html), `Gamma("log")`,
`"lognormal"`, `"exponential"` or a distribution made with
[`nmar_family()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_family.md).

``` r

set.seed(5)
smoker <- rbinom(n, 1, plogis(0.5 * x1 + x2))
dat$smoker <- ifelse(runif(n) < plogis(1 + 0.3 * x1 - smoker), smoker, NA)
nmar(smoker ~ x2 | x1, data = dat, method = method_exptilt(family = binomial()))
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, Riddles-Kim-Im score
#> Response model: logit, smoker + x1
#> Instruments: x2
#> Respondents: 928 of 1500
#> Mean of respondents: 0.387931
#> Mean of smoker: 0.488373 (se 0.025204, 95% CI: 0.438974, 0.537771)
mean(smoker)
#> [1] 0.486
```

For an outcome with several categories use
`method = "exptilt_categorical"`.

**Skewed outcomes and fractional weights.** Incomes are often
log-normal, and response often falls with income. Then the expected
values of nonrespondents under the model do not exist. With
`expectation = "fractional"`, the default for `"lognormal"` and
`"exponential"`, they are weighted means over the outcomes of
respondents, as in Riddles, Kim and Im (2016). The standard error comes
from a bootstrap with 50 samples; use `bootstrap_reps` for another
number and [`set.seed()`](https://rdrr.io/r/base/Random.html) to
reproduce it.

``` r

set.seed(2)
income <- exp(0.5 + 0.3 * x1 + 0.5 * x2 + rnorm(n, sd = 0.4))
dat$income <- ifelse(runif(n) < plogis(1.5 - 0.4 * income), income, NA)
nmar(income ~ x2 | x1, data = dat, method = method_exptilt(family = "lognormal"))
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, Riddles-Kim-Im score, fractional weights
#> Response model: logit, income + x1
#> Instruments: x2
#> Respondents: 983 of 1500
#> Mean of respondents: 1.791376
#> Mean of income: 2.179767 (se 0.060059, 95% CI: 2.062053, 2.297481)
mean(income)
#> [1] 2.196629
```

**Large samples.** With fractional weights the outcomes of respondents
are replaced by a grid of points if the sample is large. The number of
points is in the output. `exact = TRUE` uses all outcomes, which takes
much more time and changes the mean by much less than its standard
error:

``` r

large <- hbsurvey[hbsurvey$income > 0 & hbsurvey$expenditure > 0, ]
large$y <- log(large$expenditure)
large$z <- log(large$income)
large$y[runif(nrow(large)) > plogis(7 - 0.8 * large$y)] <- NA
nmar(y ~ z + noper | noper, data = large,
     method = method_exptilt(expectation = "fractional", bootstrap_reps = 0))
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, Riddles-Kim-Im score, fractional weights (216 grid points)
#> Response model: logit, y + noper
#> Instruments: z
#> Respondents: 23634 of 32291
#> Mean of respondents: 7.344276
#> Mean of y: 7.417692
```

## Sampling weights and survey designs

Weights are given in `weights`, a complex sample as a design of the
`survey` package. The standard errors then refer to the finite
population.

``` r

nmar(y ~ x2 | x1, data = dat, method = "exptilt", weights = w)
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, Morikawa-Kim score
#> Response model: logit, y + x1
#> Instruments: x2
#> Respondents: 915 of 1500
#> Population size: 3004.534675 (sum of weights)
#> Mean of respondents: 0.772952
#> Mean of y: 0.988357 (se 0.042625, 95% CI: 0.904746, 1.071968)
```

``` r

design <- survey::svydesign(ids = ~1, weights = ~w, data = dat)
nmar(y ~ x2 | x1, data = design, method = "exptilt")
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, Morikawa-Kim score
#> Response model: logit, y + x1
#> Instruments: x2
#> Respondents: 915 of 1500
#> Population size: 3004.534675 (sum of weights)
#> Mean of respondents: 0.772952
#> Mean of y: 0.988357 (se 0.042625, 95% CI: 0.904746, 1.071968)
```

## Weights and imputed values

[`weights()`](https://rdrr.io/r/stats/weights.html) gives the
respondents’ weights, corrected for nonresponse. Use them for other
variables; the reported mean of `y` also uses expected values for
nonrespondents and differs slightly from the weighted mean.
[`nmar_impute()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_impute.md)
draws values for the nonrespondents.

``` r

w <- weights(fit, scale = "population")
c(reported = fit$y_hat, weighted = weighted.mean(dat$y[observed], w))
#>  reported  weighted 
#> 1.0026818 0.9981321
head(nmar_impute(fit, M = 2, seed = 1))
#>   row imp           y         x2         x1
#> 1   1   1  1.03899971  0.8500435 -0.6264538
#> 2   2   1  0.67578438 -0.9253130  0.1836433
#> 3   6   1 -0.07865087 -0.1819744 -0.8204684
#> 4   8   1  3.95739643  1.3292082  0.7383247
#> 5  12   1  1.44668659 -0.2627051  0.3898432
#> 6  13   1 -0.80040402 -1.2101419 -0.6212406
```

## References

- Morikawa, K., and Kim, J. K. (2021). Semiparametric optimal estimation
  with nonignorable nonresponse data. The Annals of Statistics, 49(5),
  2991-3014. <https://doi.org/10.1214/21-AOS2070>
- Riddles, M. K., Kim, J. K., and Im, J. (2016). A
  propensity-score-adjustment method for nonignorable nonresponse.
  Journal of Survey Statistics and Methodology, 4(2), 215-245.
  <https://doi.org/10.1093/jssam/smv047>
