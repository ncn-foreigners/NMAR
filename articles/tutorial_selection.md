# Selection Models

``` r

library(NMAR)
```

`method = "selection"` estimates a mean when response depends on the
outcome itself. It combines

- a **response model**: the probability of response depends on the
  outcome and on some covariates,
- an **outcome model** for the **full sample**, respondents and
  nonrespondents.

In *Exponential Tilting* the second model is for the respondents only. A
model for the full sample can be used to impute values for
nonrespondents, also if their covariates are not known.

## Three estimators

| [`method_selection()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md) | Method | Needs | Instrument |
|----|----|----|----|
| `"calibration"`, the default | weights reproduce the totals of the covariates of the response model and of the predicted outcome (Pfeffermann and Sikov, 2011) | covariates of nonrespondents, or totals | only left of the bar |
| `"likelihood"` | maximum likelihood of both models | covariates of nonrespondents, correct distribution of the outcome | only left of the bar |
| `"heckman"` | Heckman (1979), normal outcome | as `"likelihood"` | only right of the bar |

The **formula** is `y ~ a | b`: `a` and `b` are in the outcome model,
`b` is in the response model together with `y`. An instrument left of
`|` is related to `y`, but does not affect response given `y` and `b`.
For `"heckman"` the outcome model contains only `a`, see below.

## First example

The data are those of the vignette *Exponential Tilting*. Response
depends on the outcome and on `x1`, and `x2` is the instrument. The true
mean is 1.

``` r

set.seed(1)
n <- 1500
x1 <- rnorm(n)
x2 <- rnorm(n)
y <- 1 + 0.5 * x1 + 0.8 * x2 + rnorm(n, sd = 0.8)
observed <- runif(n) < plogis(0.9 + 0.3 * x1 - 0.5 * y)
dat <- data.frame(y = ifelse(observed, y, NA), x1, x2, w = runif(n, 1, 3))

fit <- nmar(y ~ x1 + x2 | x1, data = dat, method = "selection")
summary(fit)
#> NMAR Result
#> ------------
#> Estimator: selection model, calibration
#> Response model: logit, y + x1
#> Instruments: x2
#> Respondents: 915 of 1500
#> Mean of respondents: 0.771979
#> Mean of y: 1.003103 (se 0.041418, 95% CI: 0.921926, 1.084280)
#> 
#> Response model:
#>              Estimate Std. Error   z value Pr(>|z|)
#> (Intercept)  0.935850   0.101021  9.263942  0.0e+00
#> y           -0.453733   0.067891 -6.683230  0.0e+00
#> x1           0.274257   0.065463  4.189492  2.8e-05

c(all_units = mean(y), respondents = mean(dat$y, na.rm = TRUE), selection = fit$y_hat)
#>   all_units respondents   selection 
#>   1.0031385   0.7719791   1.0031033
```

With one instrument and a linear model this is the estimate of
`method = "calib"`. With several instruments the outcome model combines
them into one variable, the predicted outcome.

## Weights or predictions

By default the estimate is the mean of respondents, weighted by the
inverse of their response probabilities. It does not need the correct
distribution of the outcome. With `imputation = TRUE` respondents keep
their values and nonrespondents get a prediction:

``` r

nmar(y ~ x1 + x2 | x1, data = dat, method = method_selection(imputation = TRUE))
#> NMAR Result
#> ------------
#> Estimator: selection model, calibration
#> Response model: logit, y + x1
#> Instruments: x2
#> Respondents: 915 of 1500
#> Mean of respondents: 0.771979
#> Mean of y: 1.002638 (se 0.042345, 95% CI: 0.919643, 1.085634)
```

This relies much more on the outcome model. In simulations with skewed
errors (2000 units) the 95% intervals covered the true mean in 38 to 51%
of the samples, those of the weighted mean in 90 to 95%. With normal
errors both were equally precise.
[`nmar_gof()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_gof.md)
tests the outcome model with the respondents:

``` r

nmar_gof(fit, B = 100, seed = 1)
#> Goodness of fit of the respondents' model; parametric bootstrap, B = 100 
#> 
#>                KS      CM     AD      C3      C4
#> statistic 0.01468 0.02953 0.2186 -0.1270 -0.4135
#> p.value   0.96040 0.85150 0.8317  0.9703  0.9901
```

## Imputed values

[`nmar_impute()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_impute.md)
draws values for the nonrespondents, here one value for each:

``` r

imputed <- nmar_impute(fit, M = 1, seed = 1)
head(imputed)
#>   row imp          y         x1         x2
#> 1   1   1 -0.2111398 -0.6264538  0.8500435
#> 2   2   1  0.5249178  0.1836433 -0.9253130
#> 3   6   1 -0.4195765 -0.8204684 -0.1819744
#> 4   8   1  3.8288757  0.7383247  1.3292082
#> 5  12   1  0.9810027  0.3898432 -0.2627051
#> 6  13   1 -1.0177396 -0.6212406 -1.2101419
```

**Covariates of nonrespondents are not known.** Pfeffermann and Sikov
(2011) impute them as well. The data need a row for each nonrespondent,
and the totals must be known. We delete the covariates of nonrespondents
and use the totals of the sample:

``` r

missing <- dat
missing[!observed, c("x1", "x2")] <- NA
totals <- c("(Intercept)" = n, x1 = sum(x1), x2 = sum(x2))

fit_missing <- nmar(y ~ x1 + x2 | x1, data = missing,
                    method = method_selection(imputation = TRUE, totals = totals))
fit_missing
#> NMAR Result
#> ------------
#> Estimator: selection model, calibration
#> Response model: logit, y + x1
#> Instruments: x2
#> Respondents: 915 of 1500
#> Population size: 1500 (given), sum of weights: 1500
#> Mean of respondents: 0.771979
#> Mean of y: 1.001309 (se 0.037264, 95% CI: 0.928274, 1.074345)

imputed <- nmar_impute(fit_missing, M = 5, covariates = "impute", seed = 1)
rbind(true = colMeans(cbind(y, x1, x2)[!observed, ]),
      imputed = colMeans(imputed[, c("y", "x1", "x2")]),
      respondents = colMeans(cbind(y, x1, x2)[observed, ]))
#>                     y          x1         x2
#> true        1.3646954 -0.03371139  0.2383134
#> imputed     1.3693194 -0.03593029  0.2501044
#> respondents 0.7719791  0.00718994 -0.1517727
```

The rows show means of nonrespondents, true and imputed, and the means
of respondents.

## Other outcomes

`family` gives the outcome model:
[`gaussian()`](https://rdrr.io/r/stats/family.html),
[`binomial()`](https://rdrr.io/r/stats/family.html),
[`poisson()`](https://rdrr.io/r/stats/family.html), `Gamma("log")`,
`"lognormal"`, `"exponential"` or a distribution made with
[`nmar_family()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_family.md).

``` r

set.seed(5)
smoker <- rbinom(n, 1, plogis(0.5 * x1 + x2))
dat$smoker <- ifelse(runif(n) < plogis(1 + 0.3 * x1 - smoker), smoker, NA)
nmar(smoker ~ x1 + x2 | x1, data = dat, method = method_selection(family = binomial()))
#> NMAR Result
#> ------------
#> Estimator: selection model, calibration
#> Response model: logit, smoker + x1
#> Instruments: x2
#> Respondents: 928 of 1500
#> Mean of respondents: 0.387931
#> Mean of smoker: 0.485219 (se 0.025239, 95% CI: 0.435751, 0.534687)
mean(smoker)
#> [1] 0.486
```

Response must depend on the outcome as it is in the formula. If it
depends on an income, a model for the indicator of a high income is
wrong: estimate its share with the weights of the model for income
instead.

## Maximum likelihood

The likelihood uses the whole distribution of the outcome. This gives
little here, and a wrong distribution causes bias:

``` r

fit_ml <- nmar(y ~ x1 + x2 | x1, data = dat, method = method_selection("likelihood"))
fit_ml
#> NMAR Result
#> ------------
#> Estimator: selection model, maximum likelihood
#> Response model: logit, y + x1
#> Instruments: x2
#> Respondents: 915 of 1500
#> Mean of respondents: 0.771979
#> Mean of y: 0.999170 (se 0.042300, 95% CI: 0.916264, 1.082076)
```

[`nmar_select()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_select.md)
compares response models by their likelihood. Here the outcome must be
written:

``` r

nmar_select(fit_ml, ~ y, ~ y + x1, ~ y + x1 + I(x1^2), ~ x1 + x2)
#> Response models compared on the observed pseudo-likelihood (n = 1500, r = 915)
#> 
#>                  par   logLik AIC diff.    mean
#> y                  2 -2088.94     19.41 0.96298
#> y + x1             3 -2078.36      0.14 1.00280
#> y + x1 + I(x1^2)   4 -2078.30      2.04 1.00290
#> x1 + x2            3 -2078.29      0.00 0.88787
#> 
#> No BIC: it needs a candidate that contains all others.
#> 
#> Likelihood ratio tests of nested models (corrected for the design):
#>  smaller           larger    LR df scale  p.value
#>        y           y + x1 21.17  1  0.98 3.49e-06
#>        y y + x1 + I(x1^2) 21.28  2  0.99 2.27e-05
#>   y + x1 y + x1 + I(x1^2)  0.11  1  1.01    0.737
#> 
#> A model with the outcome and one with further covariates can fit equally well;
#> the choice between them rests on the exclusion restriction, not on the data.
```

The last model is response at random. It fits as well as `y + x1`, but
gives another mean. This is always possible: the likelihood cannot show
that response depends on the outcome. The instrument does this, and it
is an assumption.

## Heckman’s model

In Heckman’s model response does not depend on the outcome itself, but
on an unobserved variable that is correlated with the error of the
outcome model:

y = x^T \beta + \sigma \varepsilon, \qquad R = 1 \text{ if } v^T
\delta + u \> 0, \qquad \text{cor}(\varepsilon, u) = \rho.

The instrument is a variable that affects response, but not the outcome.
An example is an incentive that was given to a random part of the
sample. In the formula it stands only **right** of `|`, and covariates
that affect both stand on both sides. In the next data `z` is the
instrument and the true mean is 1:

``` r

set.seed(4)
z <- rnorm(n)
e <- rnorm(n)
u <- 0.6 * e + 0.8 * rnorm(n)
y_h <- 1 + 0.8 * x1 + e
heck <- data.frame(y = ifelse(0.4 + 0.5 * x1 + 0.8 * z + u > 0, y_h, NA), x1, z)

fit_h <- nmar(y ~ x1 | x1 + z, data = heck, method = method_selection("heckman"))
fit_h
#> NMAR Result
#> ------------
#> Estimator: selection model, Heckman
#> Response model: probit, y + x1 + z
#> Instruments: z
#> Respondents: 902 of 1500
#> Mean of respondents: 1.466582
#> Mean of y: 1.044742 (se 0.056465, 95% CI: 0.934073, 1.155412)
c(all_units = mean(y_h), respondents = mean(heck$y, na.rm = TRUE), heckman = fit_h$y_hat)
#>   all_units respondents     heckman 
#>    1.023626    1.466582    1.044742
```

[`coef()`](https://rdrr.io/r/stats/coef.html) has the coefficients of
response given the outcome. Those of the equations above (\delta, \rho
and \sigma) are in

``` r

fit_h$extra$fit$heckman
#>              estimate         se
#> (Intercept) 0.3986226 0.03970452
#> x1          0.5143921 0.04075110
#> z           0.9056923 0.05015526
#> rho         0.5637165 0.07351717
#> sigma       0.9664175 0.02901833
```

The model rests on the normal distribution of both errors, and the mean
uses predictions by default.

## Weights and survey designs

Weights are given in `weights`, a complex sample as a design of the
`survey` package. Standard errors are analytic and include the
estimation of both models.

``` r

nmar(y ~ x1 + x2 | x1, data = dat, method = "selection", weights = w)
#> NMAR Result
#> ------------
#> Estimator: selection model, calibration
#> Response model: logit, y + x1
#> Instruments: x2
#> Respondents: 915 of 1500
#> Population size: 3004.534675 (sum of weights)
#> Mean of respondents: 0.772952
#> Mean of y: 0.985374 (se 0.043450, 95% CI: 0.900145, 1.070602)
```

[`nmar_diagnostics()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md),
[`nmar_weak_ci()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_weak_ci.md),
[`nmar_sensitivity()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_sensitivity.md)
and
[`nmar_replicate()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_replicate.md)
work as for `method = "calib"`, see the vignette *Calibration
Weighting*. Some of them need the default estimator.

## Which estimator?

- Start with `"calibration"`. It needs the outcome model least.
- Use `imputation = TRUE` or
  [`nmar_impute()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_impute.md)
  if you need values for nonrespondents, and check the outcome model.
- Use `"heckman"` if you have a variable that affects response but not
  the outcome, and no instrument of the other kind.
- Use `"likelihood"` only if you are sure about the distribution of the
  outcome.

## References

- Heckman, J. J. (1979). Sample selection bias as a specification error.
  Econometrica, 47(1), 153-161. <https://doi.org/10.2307/1912352>
- Pfeffermann, D., and Sikov, A. (2011). Imputation and estimation under
  nonignorable nonresponse in household surveys with missing covariate
  information. Journal of Official Statistics, 27(2), 181-209.
