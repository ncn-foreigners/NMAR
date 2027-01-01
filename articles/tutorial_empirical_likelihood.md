# Empirical Likelihood

``` r

library(NMAR)
```

`method = "el"` estimates a mean when response depends on the outcome
itself. It is the empirical likelihood estimator of Qin, Leung and Shao
(2002). It needs

- a **response model**: the probability of response depends on the
  outcome and on some covariates,
- **auxiliary variables** with known means, or known for all units of
  the sample. The weighted respondents reproduce these means.

No model for the outcome is needed. The equations are in the article
[Empirical Likelihood Theory for
NMAR](https://ncn-foreigners.ue.poznan.pl/NMAR/articles/el_empirical_likelihood_theory.html).

## Formula

`y ~ a | b`

- `y` is the outcome, `NA` for nonrespondents.
- `a`, left of `|`: auxiliary variables.
- `b`, right of `|`: covariates of the response model. The outcome is
  always in the response model; you can write it, `y ~ a | y + b`.
- A covariate that affects response should stand on both sides if it is
  known for nonrespondents or has a known mean: `y ~ x1 + x2 | x1`.
- **Instrument**: at least one variable must stand only left of `|`. It
  is related to `y`, but does not affect response given `y` and `b`. So
  `y ~ x1 | x1` has no unique solution: the estimate is `NA`, with a
  warning.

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

fit <- nmar(y ~ x1 + x2 | x1, data = dat, method = "el")
summary(fit)
#> NMAR Result
#> ------------
#> Estimator: empirical likelihood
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

c(all_units = mean(y), respondents = mean(dat$y, na.rm = TRUE), el = fit$y_hat)
#>   all_units respondents          el 
#>   1.0031385   0.7719791   1.0031033
```

[`coef()`](https://rdrr.io/r/stats/coef.html),
[`confint()`](https://rdrr.io/r/stats/confint.html),
[`se()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/se.md),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) (response
probabilities) and
[`generics::tidy()`](https://generics.r-lib.org/reference/tidy.html) and
[`generics::glance()`](https://generics.r-lib.org/reference/glance.html)
give parts of the result.

[`nmar_diagnostics()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md)
shows whether the instrument is strong enough, and
[`nmar_sensitivity()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_sensitivity.md)
how the mean changes if the instrument affects response directly:

``` r

nmar_diagnostics(fit)
#> Diagnostics for the response model
#> 
#> First-stage F for the excluded covariates (x2):
#>   F(1, 912) = 653, partial correlation with y 0.723
#> Over-identification (3 totals):
#>   not available: as many known totals as response parameters: nothing to test 
#> Weights w/p: smallest p 0.291, largest share of the total 0.00229, effective sample size 873 of 915
nmar_sensitivity(fit)
#> Sensitivity to the exclusion restriction
#> 
#> Direct effects on response: delta = kappa * (x2 = 0.828)
#> kappa is the direct effect per unit of y predicted by these covariates;
#> compare gamma_y = -0.454 (SE 0.068) at kappa = 0.
#> phi is the scale of proxy pattern-mixture analysis: 1 = no direct effect (exclusion
#> restriction), 0 = no effect of y (response at random); NA outside [0, 1].
#> 
#>   kappa  phi gamma_y    mean   lower   upper strength
#>  -0.457 0.00  0.0000 0.88941 0.80954 0.96928     0.39
#>  -0.366 0.25 -0.0892 0.91177 0.83182 0.99171     0.31
#>  -0.263 0.50 -0.1920 0.93752 0.85738 1.01770     0.23
#>  -0.142 0.75 -0.3120 0.96756 0.88704 1.04810     0.12
#>   0.000 1.00 -0.4540 1.00310 0.92193 1.08430     0.00
#> 
#> Union of the 95% intervals over this range:
#>        lower  upper
#> mean 0.80954 1.0843
#> 
#> strength: SD of the direct effect in the linear predictor, given the response-model
#> covariates. For comparison: x1 0.28, y 0.54.
#> 
#> Change of the estimates if one covariate has a direct effect of strength 0.1:
#>      mean
#> x2 0.0291
```

## Known means

By default the means of the auxiliary variables are estimated from the
sample. Known means of the population are given in `auxiliary_means`,
with the names of the model matrix (`sexF` for level `F` of the factor
`sex`):

``` r

nmar(y ~ x1 + x2 | x1, data = dat,
     method = method_el(auxiliary_means = c(x1 = 0, x2 = 0)))
#> NMAR Result
#> ------------
#> Estimator: empirical likelihood
#> Response model: logit, y + x1
#> Instruments: x2
#> Respondents: 915 of 1500
#> Mean of respondents: 0.771979
#> Mean of y: 1.007320 (se 0.037492, 95% CI: 0.933837, 1.080803)
```

Means of another survey are given as the result of
[`survey::svymean()`](https://rdrr.io/pkg/survey/man/surveysummary.html).
The standard error then includes their sampling error.

**Data of respondents only.** Without rows for nonrespondents the method
needs the known means and the number of all sampled units:

``` r

nmar(y ~ x1 + x2 | x1, data = dat[observed, ],
     method = method_el(auxiliary_means = c(x1 = 0, x2 = 0), n_total = n))
#> NMAR Result
#> ------------
#> Estimator: empirical likelihood
#> Response model: logit, y + x1
#> Instruments: x2
#> Respondents: 915 of 1500
#> Mean of respondents: 0.771979
#> Mean of y: 1.007320 (se 0.037492, 95% CI: 0.933837, 1.080803)
```

**Covariates known only for respondents** can stand only right of `|`.
Their coefficients are then identified by the auxiliary variables alone,
often poorly. Here this needs a second instrument, `x3`:

``` r

set.seed(2)
dat$x3 <- y + rnorm(n, sd = 2)
both <- nmar(y ~ x1 + x2 + x3 | x1, data = dat, method = "el")
right <- nmar(y ~ x2 + x3 | x1, data = dat, method = "el")
c(both_sides = se(both), right_only = se(right))
#> both_sides right_only 
#> 0.04032809 0.05333377
```

With more auxiliary variables than needed,
[`summary()`](https://rdrr.io/r/base/summary.html) also reports a test
of the response model:

``` r

both$diagnostics$test
#> $J
#> [1] 0.1791939
#> 
#> $df
#> [1] 1
#> 
#> $p.value
#> [1] 0.6720669
#> 
#> $note
#> NULL
```

## Options

Options are given with
[`method_el()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_el.md).

**Link of the response model:** `family` is `"logit"`, `"probit"` or
`"cloglog"`.

``` r

nmar(y ~ x1 + x2 | x1, data = dat, method = method_el(family = "probit"))
#> NMAR Result
#> ------------
#> Estimator: empirical likelihood
#> Response model: probit, y + x1
#> Instruments: x2
#> Respondents: 915 of 1500
#> Mean of respondents: 0.771979
#> Mean of y: 1.003074 (se 0.041378, 95% CI: 0.921975, 1.084174)
```

**Standard errors** are analytic. `variance_method = "bootstrap"`
repeats the estimation for resampled units, or for replicate weights of
a survey design (package `svrep`). Use
[`set.seed()`](https://rdrr.io/r/base/Random.html) to reproduce it, and
several hundred samples in an analysis:

``` r

set.seed(3)
boot <- nmar(y ~ x1 + x2 | x1, data = dat,
             method = method_el(variance_method = "bootstrap", bootstrap_reps = 50))
c(analytic = se(fit), bootstrap = se(boot))
#>   analytic  bootstrap 
#> 0.04141769 0.04628549
```

The bootstrap runs in parallel if `future.apply` is installed and a
[`future::plan()`](https://future.futureverse.org/reference/plan.html)
with several workers is set.

**Extreme weights** can be limited with `trim_cap`. The auxiliary means
are then not reproduced exactly, and the standard error needs the
bootstrap. The concentration of the weights is in the diagnostics: the
largest share of one respondent and the effective sample size.

``` r

fit$diagnostics[c("weight_max_share", "weight_ess")]
#> $weight_max_share
#> [1] 0.002292776
#> 
#> $weight_ess
#> [1] 872.6471
```

## Sampling weights and survey designs

Weights are given in `weights`, a complex sample as a design of the
`survey` package. The standard errors then refer to the finite
population.

``` r

nmar(y ~ x1 + x2 | x1, data = dat, method = "el", weights = w)
#> NMAR Result
#> ------------
#> Estimator: empirical likelihood
#> Response model: logit, y + x1
#> Instruments: x2
#> Respondents: 915 of 1500
#> Population size: 3004.534675 (sum of weights)
#> Mean of respondents: 0.772952
#> Mean of y: 0.985374 (se 0.043450, 95% CI: 0.900145, 1.070602)
```

An example with clusters: the schools `apiclus1` of the `survey`
package, where we delete some values of `api00`. Response depends on
`api00` and on `ell`, and `meals` is the instrument.

``` r

data(api, package = "survey")
set.seed(42)
apiclus1$y <- apiclus1$api00
p <- plogis(-0.5 + 0.4 * scale(apiclus1$api00)[, 1] + 0.2 * scale(apiclus1$ell)[, 1])
apiclus1$y[runif(nrow(apiclus1)) > p] <- NA

design <- survey::svydesign(id = ~dnum, weights = ~pw, fpc = ~fpc, data = apiclus1)
nmar(y ~ ell + meals | ell, data = design, method = "el")
#> NMAR Result
#> ------------
#> Estimator: empirical likelihood
#> Response model: logit, y + ell
#> Instruments: meals
#> Respondents: 65 of 183
#> Population size: 6194.000324 (sum of weights)
#> Mean of respondents: 657.169231
#> Mean of y: 632.168654 (se 21.957553, 95% CI: 585.074386, 679.262922)
survey::svymean(~api00, design)
#>         mean     SE
#> api00 644.17 23.542
```

If the weights were rescaled, for example to the sample size, give the
population size in `n_total`. In a stratified design the shares of the
strata are reproduced too (`strata_augmentation`).

## Weights and other statistics

[`weights()`](https://rdrr.io/r/stats/weights.html) gives the
respondents’ weights, corrected for nonresponse. They sum to 1, or to
the size of the population with `scale = "population"`. Their weighted
mean is the reported mean.

``` r

w_el <- weights(fit, scale = "population")
c(reported = fit$y_hat, weighted = weighted.mean(dat$y[observed], w_el))
#> reported weighted 
#> 1.003103 1.003103
```

They can be used for other variables of the respondents.
[`nmar_replicate()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_replicate.md)
gives a design for the functions of the `survey` package, with standard
errors that include the estimation of the response model:

``` r

replicates <- nmar_replicate(fit, refit = FALSE, seed = 1)
survey::svymean(~ y + I(y > 2), replicates$design)
#>                  mean     SE
#> y             1.00310 0.0409
#> I(y > 2)FALSE 0.77487 0.0145
#> I(y > 2)TRUE  0.22513 0.0145
```

## If something goes wrong

- **The estimate is `NA`.** There are fewer auxiliary variables than
  response coefficients besides the intercept, or no response model
  reproduces the means. The warning says which. Check the instrument and
  the units of `auxiliary_means`. `control = list(maxit = 500)` allows
  more iterations.
- **Several solutions.** A warning says that there is more than one,
  mostly with a skewed outcome. All of them are in
  `fit$diagnostics$roots`.
- **A weak instrument** gives unstable estimates and wrong intervals.
  See
  [`nmar_diagnostics()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md);
  [`nmar_weak_ci()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_weak_ci.md)
  gives intervals that are valid for any strength.

## References

- Qin, J., Leung, D., and Shao, J. (2002). Estimation with survey data
  under nonignorable nonresponse or informative sampling. Journal of the
  American Statistical Association, 97(457), 193-200.
  <https://doi.org/10.1198/016214502753479338>
