# Semiparametric Response Model

``` r

library(NMAR)
```

Most methods of the package assume that the log odds of response are
linear in the covariates. If they are not, the estimate can be biased.
`method = "semiparametric"` needs no form for the covariates, only for
the effect of the outcome (Kim and Yu, 2011; Shao and Wang, 2016).

## Model

\log \frac{P(R = 1 \mid y, a, b)}{P(R = 0 \mid y, a, b)} = g(b) + \gamma
y

- g is **any function** of the covariates b. You do not specify it: it
  is estimated from the data.
- a are the instruments: related to y given b, without an effect on
  response given y and b.
- There is no interaction of y and b.

For a given \gamma the function follows from a comparison of respondents
and nonrespondents with similar covariates, where K_i(b) is large for
units close to b:

g(b) = \log \frac{\sum\_{R_i = 1} w_i K_i(b) \exp(-\gamma
y_i)}{\sum\_{R_i = 0} w_i K_i(b)}.

\gamma solves the equation of the efficient score. It uses a linear (for
a binary outcome, logit) model of the outcome among respondents. A wrong
one costs precision, but causes no bias.

## Formula

`y ~ a | b`

- `y` is the outcome, numeric or 0/1, `NA` for nonrespondents.
- `a`, left of `|`: the instruments, at least one. Functions of `b` are
  no instruments here.
- `b`, right of `|`: the covariates of g, written without splines or
  polynomials.

| Right of the bar | g                               |
|------------------|---------------------------------|
| `1`              | a constant                      |
| `region`         | one value for each region       |
| `x`              | a curve                         |
| `x + region`     | a curve for each region         |
| `x1 + x2`        | a surface, with the interaction |

There can be any number of categorical covariates and at most two
continuous ones. All covariates must be known for nonrespondents.

## Example

Response depends on the outcome and on `x` by a sine function, and `z`
is the instrument. The mean of the outcome depends on `x` in the same
way. The true mean is 1.

``` r

set.seed(1)
n <- 2000
x <- runif(n, -2, 2)
z <- rnorm(n)
g <- 1 + 1.2 * sin(2 * x)
y <- g + 0.8 * z + rnorm(n)
observed <- runif(n) < plogis(g - 0.5 * y)
dat <- data.frame(y = ifelse(observed, y, NA), x, z, w = runif(n, 1, 3),
                  region = sample(c("a", "b"), n, TRUE))

fit <- nmar(y ~ z | x, data = dat, method = "semiparametric")
summary(fit)
#> NMAR Result
#> ------------
#> Estimator: semiparametric response model, normal working model
#> Response model: logit, y + g(x)
#> Instruments: z
#> Respondents: 1206 of 2000
#> Mean of respondents: 0.807839
#> Mean of y: 1.002424 (se 0.046848, 95% CI: 0.910603, 1.094245)
#> 
#> Response model:
#>    Estimate Std. Error   z value Pr(>|z|)
#> y -0.544565   0.071898 -7.574153        0
```

`method = "exptilt"` with a linear effect of `x` is far from the truth,
although the instrument is strong:

``` r

linear <- nmar(y ~ z + x | x, data = dat, method = "exptilt")
c(all_units = mean(y), respondents = mean(dat$y, na.rm = TRUE),
  semiparametric = fit$y_hat, linear = linear$y_hat)
#>      all_units    respondents semiparametric         linear 
#>      0.9731796      0.8078389      1.0024243      1.2545891
```

## The estimated function

`diagnostics$response_function` has the covariates of g and its value
for all units. The line is the true function:

``` r

r <- fit$diagnostics$response_function
plot(r$x, r$g, pch = 20, cex = 0.5, xlab = "x", ylab = "g(x)")
curve(1 + 1.2 * sin(2 * x), add = TRUE, col = 2, lwd = 2)
```

![Estimated function g of x as points, close to the true sine
curve](tutorial_semiparametric_files/figure-html/unnamed-chunk-4-1.png)

The function is not reliable at the ends, where there are few units. If
the plot shows a simple form, a parametric model is possible as well,
for example `method = "exptilt"` with `poly(x, 2)` on both sides of `|`.

## Several covariates

A function for each region:

``` r

nmar(y ~ z | x + region, data = dat, method = "semiparametric")
#> NMAR Result
#> ------------
#> Estimator: semiparametric response model, normal working model
#> Response model: logit, y + g(x, region)
#> Instruments: z
#> Respondents: 1206 of 2000
#> Mean of respondents: 0.807839
#> Mean of y: 0.993134 (se 0.046001, 95% CI: 0.902974, 1.083295)
```

Every combination of categories with nonrespondents needs respondents,
and with a continuous covariate many of them.

## When is it worth it?

Bias of the mean and coverage of 95% intervals in 400 simulated samples
of 1000 units. The mean of the outcome contains the same g; the mean of
respondents had a bias between -0.30 and -0.15. The last column is
`"exptilt"` with natural splines without interactions.

| g                              | semiparametric |     linear |    splines |
|--------------------------------|---------------:|-----------:|-----------:|
| linear                         |     0.000, 94% | 0.002, 95% | 0.001, 95% |
| sine                           |    -0.001, 95% | 0.228, 20% | 0.044, 91% |
| step                           |     0.004, 94% | 0.092, 77% | 0.030, 93% |
| product of two covariates      |    -0.007, 94% | 0.268, 24% | 0.202, 22% |
| slopes that differ by category |    -0.003, 94% | 0.243, 15% | 0.216, 16% |

With a linear g the method loses nothing. A weak instrument draws the
estimate towards that of response at random. If the instrument shifted
the outcome by only 0.1 residual standard deviations, the bias was
-0.155 and the coverage 90%.

## Bandwidth

The width of the kernel is chosen automatically. The mean depends little
on it:

``` r

h <- fit$diagnostics$bandwidth
sapply(c(half = 0.5, default = 1, double = 2), function(k) {
  e <- nmar(y ~ z | x, data = dat, method = method_semiparametric(bandwidth = k * h))
  c(mean = e$y_hat, se = se(e))
})
#>           half    default     double
#> mean 0.9986942 1.00242428 0.99876099
#> se   0.0466289 0.04684832 0.04637332
```

## Weights, survey designs and known totals

Weights are given in `weights`, a complex sample as a design of the
`survey` package. Standard errors are analytic.

``` r

nmar(y ~ z | x, data = dat, method = "semiparametric", weights = w)
#> NMAR Result
#> ------------
#> Estimator: semiparametric response model, normal working model
#> Response model: logit, y + g(x)
#> Instruments: z
#> Respondents: 1206 of 2000
#> Population size: 3980.34579 (sum of weights)
#> Mean of respondents: 0.814681
#> Mean of y: 1.008023 (se 0.047426, 95% CI: 0.915013, 1.101034)
```

There is no argument for population totals. If they are known, calibrate
the design first, for example with
`survey::calibrate(design, ~ z + x, totals, calfun = "raking")`; the
standard error takes this into account. If the covariates of
nonrespondents are not known, but their totals are, use
`method = "calib"`.

[`weights()`](https://rdrr.io/r/stats/weights.html) gives the sampling
weights divided by the response probabilities, for other variables. The
reported mean also uses expected values for nonrespondents and differs
slightly from the weighted mean.
[`nmar_diagnostics()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md)
and the other tools do not work with this method. To check the
instrument, fit `y ~ z + x | x` with `method = "calib"` and use them
there.

## References

- Kim, J. K., and Yu, C. L. (2011). A semiparametric estimation of mean
  functionals with nonignorable missing data. Journal of the American
  Statistical Association, 106(493), 157-165.
  <https://doi.org/10.1198/jasa.2011.tm10104>
- Shao, J., and Wang, L. (2016). Semiparametric inverse propensity
  weighting for nonignorable missing data. Biometrika, 103(1), 175-187.
  <https://doi.org/10.1093/biomet/asv071>
- Shetty, S., Ma, Y., and Zhao, J. (2025). Robust estimation under a
  semiparametric propensity model for nonignorable missing data.
  Electronic Journal of Statistics, 19(1), 956-981.
  <https://doi.org/10.1214/25-EJS2355>
- Uehara, M., Lee, D., and Kim, J. K. (2023). Statistical inference with
  semiparametric nonignorable nonresponse models. Scandinavian Journal
  of Statistics, 50(4), 1795-1817. <https://doi.org/10.1111/sjos.12652>
