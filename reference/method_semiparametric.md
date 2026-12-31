# Semiparametric response model

The response covariates affect response by an unknown function; only the
effect of the outcome has a given form (Kim and Yu, 2011; Shao and Wang,
2016). Use it with
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
if the log odds of response may not be linear in the covariates, as the
other methods assume.

## Usage

``` r
method_semiparametric(bandwidth = NULL, variance = NULL, control = list())
```

## Arguments

- bandwidth:

  Standard deviation of the normal kernel, as a share of the units in a
  combination of categories: above 0, at most 1. By default \\0.12
  n^{-1/5}\\ for one continuous covariate and \\0.2 n^{-1/6}\\ for two,
  \\n\\ units, or more if this would leave fewer than about 8
  respondents or nonrespondents under the kernel. The mean depends
  little on it: with half and twice the default the bias in the setting
  "sine" was -0.003 and 0.000, the coverage 96%.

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

**Formula:** `y ~ a | b`. The response model is \$\$\log\frac{P(R = 1
\mid y, a, b)}{P(R = 0 \mid y, a, b)} = g(b) + \gamma y\$\$ with any
function \\g\\. **You do not specify** \\g\\: it is estimated from the
data, and you only choose its covariates, those right of `|`. For a
function with a form that you choose, use
[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
with, for example, `poly(b, 2)` right of `|`. The outcome is numeric or
0/1. At least one covariate must stand only left of `|` (instrument);
functions of `b`, such as `I(b^2)`, are no instruments here. All
covariates must be observed for nonrespondents.

**Covariates in** `b`: any number of categorical ones and at most two
continuous ones, written without splines or polynomials:

|              |                                 |
|--------------|---------------------------------|
| right of `|` | \\g\\                           |
| `1`          | a constant                      |
| `region`     | one value for each region       |
| `x`          | a curve                         |
| `x + region` | a curve for each region         |
| `x1 + x2`    | a surface, with the interaction |

Every combination of categories with nonrespondents needs respondents,
and with a continuous covariate many of them.

**Estimation.** For each \\\gamma\\, respondents and nonrespondents with
similar covariates are compared: \$\$g(b) = \log\frac{\sum\_{R_i = 1}
w_i K_i(b) \exp(-\gamma y_i)}{\sum\_{R_i = 0} w_i K_i(b)}\$\$ with
survey weights \\w_i\\. \\K_i(b)\\ is 1 for units in the same category,
times a normal kernel for the ranks of the continuous covariates within
the category. \\\gamma\\ solves the equation of the efficient score
(Shetty, Ma and Zhao, 2025). It needs the distribution of `y` among
respondents: a normal, for 0/1 outcomes a logit model, linear in `a` and
with any function of `b`. A wrong one costs precision, but causes no
bias (Uehara, Lee and Kim, 2023). The mean is \$\$\sum_i w_i \\R_i y_i /
p_i + (1 - R_i / p_i) q_i\\ / \sum_i w_i\$\$ as in Uehara, Lee and Kim
(2023), who take the expected `y` of nonrespondents as \\q\\. Here \\q\\
is the function of the covariates with the smallest variance if the
model of `y` is correct.

**Assumptions:**

- The log odds of response are the sum of a function of `b` and a linear
  effect of `y`: no interaction of `y` and `b`, and the logit link.

- Instruments are related to `y` given `b`, but do not affect response
  given `y` and `b`.

**Comparison with a linear response model.** Bias of the mean and
coverage of 95% intervals in 400 simulated samples of 1000 units. The
mean of `y` contains the same \\g\\; the respondents' mean had a bias
between -0.30 and -0.15. The other two columns are
[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
with linear effects and with natural splines without interactions (4
degrees of freedom, 3 for each of two covariates) on both sides of `|`:

|                                |                |            |            |
|--------------------------------|----------------|------------|------------|
| \\g\\                          | semiparametric | linear     | splines    |
| linear                         | 0.000, 94%     | 0.002, 95% | 0.001, 95% |
| sine                           | -0.001, 95%    | 0.228, 20% | 0.044, 91% |
| step                           | 0.004, 94%     | 0.092, 77% | 0.030, 93% |
| product of two covariates      | -0.007, 94%    | 0.268, 24% | 0.202, 22% |
| slopes that differ by category | -0.003, 94%    | 0.243, 15% | 0.216, 16% |

With a linear \\g\\ the standard error is not larger than that of the
linear model. If `y` depends on `b` in another way than response, the
linear model has little bias as well.

**Other simulations** (150 to 400 samples each). Coverage was 92–97%
with 1000 and 4000 units, also for skewed errors, 0/1 outcomes, 20
categories in `b` and informative survey weights. With 150 clusters of 8
units the standard error was 6% too small and the coverage 91%. In
samples of 3000 households from
[`hbsurvey`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/hbsurvey.md)
(log expenditure, `b` = income and type of household) the bias was
-0.017, that of the respondents' mean -0.124, and the coverage 95%.

**Weak instruments** draw the estimate towards that of response at
random. If the instrument shifted `y` by 0.25 residual standard
deviations for one of its own, the bias was -0.034 and the coverage 95%
(1000 units); with 0.1 they were -0.155 and 90%.

**Population totals.** The final weights reproduce the totals of the
full sample for the categories in `b`, and approximately for its
continuous covariates, not for the instruments. Known totals can be used
in two ways:

- Calibrate the design first:
  `survey::calibrate(design, ~ a + b, totals, calfun = "raking")`. The
  standard error takes this into account. In 400 samples of 1500 units
  it reduced the standard deviation of the mean from 0.054 to 0.042;
  coverage was 95%.

- If the covariates of nonrespondents are not known, but their totals
  are, use
  [`method_calib`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_calib.md)`(totals = )`.
  For categories in `b` it has the same response model:
  `y ~ a + region | region`.

**Several solutions:** the equation is searched for \\\|\gamma\| sd(y)
\< 5\\. If it has several solutions, the one nearest to response at
random is used, with a warning, and `diagnostics$roots` has all of them.

**Result.** [`coef()`](https://rdrr.io/r/stats/coef.html) has
\\\gamma\\. The estimated \\g\\ of all units is in
`diagnostics$response_function`, for a plot; it is not reliable at the
ends of a continuous covariate, where there are few units. Standard
errors are analytic, also for survey designs, and include the estimation
of the response model. Means are divided by the sum of the weights.
[`weights()`](https://rdrr.io/r/stats/weights.html) gives the sampling
weights divided by the response probabilities, for other statistics; the
mean of `y` with these weights is slightly different from the reported
one. The functions
[`nmar_diagnostics()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md),
[`nmar_replicate()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_replicate.md)
and other tools for results do not support this method.

## References

Kim, J. K., and Yu, C. L. (2011). A semiparametric estimation of mean
functionals with nonignorable missing data. Journal of the American
Statistical Association, 106(493), 157–165.
[doi:10.1198/jasa.2011.tm10104](https://doi.org/10.1198/jasa.2011.tm10104)

Shao, J., and Wang, L. (2016). Semiparametric inverse propensity
weighting for nonignorable missing data. Biometrika, 103(1), 175–187.
[doi:10.1093/biomet/asv071](https://doi.org/10.1093/biomet/asv071)

Shetty, S., Ma, Y., and Zhao, J. (2025). Robust estimation under a
semiparametric propensity model for nonignorable missing data.
Electronic Journal of Statistics, 19(1), 956–981.
[doi:10.1214/25-EJS2355](https://doi.org/10.1214/25-EJS2355)

Uehara, M., Lee, D., and Kim, J. K. (2023). Statistical inference with
semiparametric nonignorable nonresponse models. Scandinavian Journal of
Statistics, 50(4), 1795–1817.
[doi:10.1111/sjos.12652](https://doi.org/10.1111/sjos.12652)

## See also

[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md),
[`method_calib`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_calib.md)

## Examples

``` r
set.seed(1)
n <- 1000
x1 <- rnorm(n)
x2 <- rnorm(n)
g <- 1 + 1.2 * sin(2 * x2)
y <- g + 0.8 * x1 + rnorm(n)
y[runif(n) > plogis(g - 0.5 * y)] <- NA
d <- data.frame(y, x1, x2, region = sample(c("a", "b"), n, TRUE))
fit <- nmar(y ~ x1 | x2, d, method = method_semiparametric())
fit
#> NMAR Result
#> ------------
#> Estimator: semiparametric response model, normal working model
#> Response model: logit, y + g(x2)
#> Instruments: x1
#> Respondents: 590 of 1000
#> Mean of respondents: 0.749956
#> Mean of y: 0.967460 (se 0.066184, 95% CI: 0.837742, 1.097177)

# the estimated function (points) and the true one
r <- fit$diagnostics$response_function
plot(r$x2, r$g, xlab = "x2", ylab = "g(x2)")
curve(1 + 1.2 * sin(2 * x), add = TRUE, col = 2)


# another function in each region
nmar(y ~ x1 | x2 + region, d, method = method_semiparametric())
#> NMAR Result
#> ------------
#> Estimator: semiparametric response model, normal working model
#> Response model: logit, y + g(x2, region)
#> Instruments: x1
#> Respondents: 590 of 1000
#> Mean of respondents: 0.749956
#> Mean of y: 0.977479 (se 0.066211, 95% CI: 0.847708, 1.107250)
```
