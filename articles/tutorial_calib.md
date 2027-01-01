# Calibration Weighting

``` r

library(NMAR)
```

`method = "calib"` estimates a mean when response depends on the outcome
itself. It needs only a model of response and totals of some covariates,
no model of the outcome. This is the method to start with if you are not
sure which one to use.

## Method

The probability of response depends on the outcome y_i and on covariates
v_i:

p_i(\gamma) = F(\gamma_0 + v_i^T \gamma_v + \gamma_y y_i),

with F the inverse of the logit, probit or complementary log-log link.
Respondents get the weights w_i / p_i, where w_i is the sampling weight
(1 without weights). If the response model is correct, these weights
reproduce the totals T of any covariates c_i, apart from random error.
So the coefficients \gamma are those for which

\sum\_{i \text{ responds}} \frac{w_i}{p_i(\gamma)}\\ c_i = T.

The covariates c_i contain a constant, v_i and at least one
**instrument**: a variable that is related to y, but does not affect
response given y and v. The estimate is the weighted mean of
respondents. If the totals T are known, nothing has to be known about
single nonrespondents.

## Formula

`y ~ a | b`

- `y` is the outcome, `NA` for nonrespondents.
- `b`, right of `|`: covariates of the response model. The outcome is
  always in the response model; you can write it, `y ~ a | y + b`.
- Totals of all covariates in `a` and `b` are reproduced.
  `y ~ x1 + x2 | x1` and `y ~ x2 | x1` are the same.
- The instruments stand only left of `|`.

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

fit <- nmar(y ~ x1 + x2 | x1, data = dat, method = "calib")
summary(fit)
#> NMAR Result
#> ------------
#> Estimator: calibration weighting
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

c(all_units = mean(y), respondents = mean(dat$y, na.rm = TRUE), calib = fit$y_hat)
#>   all_units respondents       calib 
#>   1.0031385   0.7719791   1.0031033
```

Response falls with the outcome, so the mean of respondents is too low.
Here the totals were estimated from the sample, which needs the
covariates of nonrespondents.

## Is the instrument good enough?

The data cannot show whether the instrument affects response directly:
this is an assumption. They show whether it is related to the outcome. F
should be well above 10:

``` r

nmar_diagnostics(fit)
#> Diagnostics for the response model
#> 
#> First-stage F for the excluded covariates (x2):
#>   F(1, 912) = 653, partial correlation with y 0.723
#> Over-identification (3 totals):
#>   not available: as many known totals as response parameters: nothing to test 
#> Weights w/p: smallest p 0.291, largest share of the total 0.00229, effective sample size 873 of 915
```

With a weak instrument the usual interval is not valid.
[`nmar_weak_ci()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_weak_ci.md)
gives a confidence set that is valid for any strength:

``` r

nmar_weak_ci(fit)
#> Identification-robust 95% confidence sets (Anderson-Rubin)
#> 
#> Known totals outside the response model (1): x2
#> First-stage F = 653
#> 
#>                      robust                     Wald
#> gamma_y     (-0.5935, -0.3251)             (-0.5868, -0.3207)
#> mean        (0.9024, 1.105)                (0.9219, 1.084)
#> 
#> Test of gamma_y = 0: AR = 51.3, df = 1, p = 7.8e-13
```

[`nmar_bias()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_bias.md)
compares the estimate with the one under response at random given the
covariates, and
[`nmar_sensitivity()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_sensitivity.md)
shows the mean if the instrument had a direct effect on response.

``` r

nmar_bias(fit)
#> Bias of the estimate under response at random
#> Covariates adjusted for: x1, x2
#> 
#>                    Estimate Std. Error
#> Response at random  0.88941   0.037890
#> Not at random       1.00310   0.041418
#> Bias of the first  -0.11369   0.015770
#> 
#> 95% interval for the bias: [-0.1446, -0.08279], p = 5.61e-13
#> Relative bias: -11.3%; bias / standard error of the first estimate: -3
```

## Population totals

Known totals are given in `totals`, with the names of the model matrix
(`sexF` for level `F` of the factor `sex`). `"(Intercept)"` is the
population size. The covariates of nonrespondents are then not used and
can be missing. Here the sample comes from a population of 100,000, in
which both covariates have the mean 0:

``` r

N <- 1e5
known <- dat
known$d <- N / n
known[!observed, c("x1", "x2")] <- NA

nmar(y ~ x1 + x2 | x1, data = known, weights = d,
     method = method_calib(totals = c("(Intercept)" = N, x1 = 0, x2 = 0)))
#> NMAR Result
#> ------------
#> Estimator: calibration weighting
#> Response model: logit, y + x1
#> Instruments: x2
#> Respondents: 915 of 1500
#> Population size: 100000 (given), sum of weights: 100000
#> Mean of respondents: 0.771979
#> Mean of y: 1.007320 (se 0.037505, 95% CI: 0.933753, 1.080887)
```

Known totals make the estimate more precise. Without rows for
nonrespondents the call is the same.

Totals can also come from **another survey** with the same covariates.
Give its design, and the standard error includes the sampling error of
its totals:

``` r

set.seed(2)
other <- data.frame(x1 = rnorm(4000), x2 = rnorm(4000), w = N / 4000)
other <- survey::svydesign(ids = ~1, weights = ~w, data = other)
nmar(y ~ x1 + x2 | x1, data = known, weights = d, method = method_calib(totals = other))
#> NMAR Result
#> ------------
#> Estimator: calibration weighting
#> Response model: logit, y + x1
#> Instruments: x2
#> Respondents: 915 of 1500
#> Population size: 100000 (given), sum of weights: 100000
#> Mean of respondents: 0.771979
#> Mean of y: 1.023109 (se 0.045837, 95% CI: 0.933197, 1.113021)
```

If only its estimates and their covariance matrix are published, use
`nmar_totals(estimates, vcov = )`.

## More totals than coefficients

With more instruments than needed the equations cannot be solved
exactly. The method then minimizes the distance between the weighted and
the given totals (Chang and Kott, 2008), and
[`summary()`](https://rdrr.io/r/base/summary.html) has a test: a small
p-value means that the response model or one of the instruments is
wrong.

``` r

set.seed(3)
dat$group <- cut(x2 + rnorm(n), c(-Inf, -1, 1, Inf), labels = c("low", "middle", "high"))
more <- nmar(y ~ x1 + x2 + group | x1, data = dat, method = "calib")
summary(more)
#> NMAR Result
#> ------------
#> Estimator: calibration weighting
#> Response model: logit, y + x1
#> Instruments: x2, group
#> Respondents: 915 of 1500
#> Mean of respondents: 0.771979
#> Mean of y: 1.002550 (se 0.041363, 95% CI: 0.921480, 1.083620)
#> 
#> Response model:
#>              Estimate Std. Error   z value Pr(>|z|)
#> (Intercept)  0.932189   0.100704  9.256704  0.0e+00
#> y           -0.451910   0.067741 -6.671166  0.0e+00
#> x1           0.272143   0.065379  4.162529  3.1e-05
#> 
#> Test of the extra totals: J = 3.169, df = 2, p = 0.205
```

`method_calib(reduce = "regression")` is the version of Kott and Liao
(2017), which has less bias but often several solutions if the outcome
is skewed. Many totals in a small sample make the intervals too short:
with 300 units and 11 totals they covered the true mean in 84 to 87% of
simulated samples instead of 95%.

## Link

``` r

sapply(c(logit = "logit", probit = "probit", cloglog = "cloglog"), function(link) {
  e <- nmar(y ~ x1 + x2 | x1, data = dat, method = method_calib(link = link))
  c(mean = e$y_hat, se = se(e))
})
#>           logit     probit    cloglog
#> mean 1.00310326 1.00307426 1.00273722
#> se   0.04141769 0.04137793 0.04114592
```

The link hardly matters here. It matters more if some response
probabilities are small.

## Survey designs and other statistics

Weights are given in `weights`, a complex sample (strata, clusters,
finite population correction) as a design of the `survey` package.
Standard errors are analytic and include the estimation of the response
model.

``` r

design <- survey::svydesign(ids = ~1, weights = ~w, data = dat)
fit_design <- nmar(y ~ x1 + x2 | x1, data = design, method = "calib")
fit_design
#> NMAR Result
#> ------------
#> Estimator: calibration weighting
#> Response model: logit, y + x1
#> Instruments: x2
#> Respondents: 915 of 1500
#> Population size: 3004.534675 (sum of weights)
#> Mean of respondents: 0.772952
#> Mean of y: 0.985374 (se 0.043450, 95% CI: 0.900145, 1.070602)
```

[`weights()`](https://rdrr.io/r/stats/weights.html) gives the final
weights of the respondents, which can be used for all variables of the
questionnaire. For standard errors of other statistics use
[`nmar_replicate()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_replicate.md),
which returns a design with replicate weights:

``` r

w_final <- weights(fit_design, scale = "population")
c(reported = fit_design$y_hat, weighted = weighted.mean(dat$y[observed], w_final))
#>  reported  weighted 
#> 0.9853735 0.9853735

replicates <- nmar_replicate(fit_design, refit = FALSE, seed = 1)
survey::svymean(~ y + I(y > 2), replicates$design)
#>                  mean     SE
#> y             0.98537 0.0428
#> I(y > 2)FALSE 0.77919 0.0150
#> I(y > 2)TRUE  0.22081 0.0150
```

## If something goes wrong

- **“not identified”**: there is no covariate only left of `|`, or there
  are fewer totals than coefficients.
- **The estimate is `NA`, the equations were not solved**: no response
  model of this form reproduces the totals. Check the units and names of
  `totals` and the population size, then the model.
- **Several solutions**: this happens mostly with a skewed outcome. The
  solution found from response at random is used, with a warning; all of
  them are in `fit$diagnostics$roots`.

## References

- Chang, T., and Kott, P. S. (2008). Using calibration weighting to
  adjust for nonresponse under a plausible model. Biometrika, 95(3),
  555-571. <https://doi.org/10.1093/biomet/asn022>
- Kott, P. S., and Liao, D. (2017). Calibration weighting for
  nonresponse that is not missing at random. Journal of Survey
  Statistics and Methodology, 5(2), 159-174.
  <https://doi.org/10.1093/jssam/smx003>
