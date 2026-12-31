# Empirical likelihood

Estimates a population mean under nonignorable nonresponse by empirical
likelihood (Qin, Leung and Shao, 2002). No model for the outcome is
needed. Use it with
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

## Usage

``` r
method_el(
  standardize = TRUE,
  trim_cap = Inf,
  on_failure = c("return", "error"),
  variance_method = c("linearization", "bootstrap", "none"),
  bootstrap_reps = 500,
  auxiliary_means = NULL,
  control = list(),
  strata_augmentation = TRUE,
  n_total = NULL,
  start = NULL,
  family = c("logit", "probit", "cloglog")
)
```

## Arguments

- standardize:

  Not used any more; results do not depend on the units.

- trim_cap:

  Largest weight (`Inf`: no trimming), on the scale where the weights
  sum to the respondents' design weights, i.e. have mean 1 for data
  frames.

- on_failure:

  If there is no solution: `"return"` a result with `NA` and a warning,
  or `"error"`.

- variance_method:

  `"linearization"` (default), `"bootstrap"` or `"none"`.

- bootstrap_reps:

  Number of bootstrap replicates.

- auxiliary_means:

  Known population means of the auxiliary variables as a named vector
  with the names of the model matrix, e.g. `sexF` for level `F` of the
  factor `sex` or `I(x^2)`, without the intercept. Means estimated from
  another, independent survey: the result of
  [`survey::svymean()`](https://rdrr.io/pkg/survey/man/surveysummary.html)
  or
  [`nmar_totals`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_totals.md)`(means, vcov = )`.
  The analytic standard error then includes their sampling error; the
  bootstrap takes them as known.

- control:

  List with any of `maxit` (iterations) and `tol` (tolerance).
  Parameters of the solver used until version 0.3.0 are ignored with a
  warning.

- strata_augmentation:

  Reproduce also the shares of the strata of a survey design (Wu, 2005)?
  Skipped with a warning for data of respondents only, because their
  shares are not those of the population. To use known shares, put the
  stratum left of `|` and give them in `auxiliary_means`.

- n_total:

  Population size: for data frames the number of sampled units, for
  survey designs on the scale of the weights. The default is the number
  of rows or the sum of the weights.

- start:

  List with `beta`, a named vector of starting values of the response
  coefficients. Those not given start at 0.

- family:

  Response model: `"logit"` (default), `"probit"`, `"cloglog"` or a list
  with `name`, `linkinv`, `mu.eta`, `score_eta` and optionally
  `d2mu.deta2`.

## Value

An object for the argument `method` of
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

## Details

**Formula:** `y ~ a | b`. The response probability depends on `y`, which
is `NA` for nonrespondents, and on the covariates `b`. The means of the
auxiliary variables `a` are reproduced. Covariates that should do both
stand in both blocks, e.g. `y ~ x1 + x2 | x1`. This is recommended for
every response covariate that is known for nonrespondents or has a known
mean. A covariate only right of `|` is needed for respondents only, but
its coefficient is then often poorly identified, which gives large
standard errors.

**Assumptions:**

- The response model is correct, including the link.

- Auxiliary variables that are not in the response model (instruments)
  are related to `y`, but do not affect response given `y` and `b`.

There is no protection against a wrong response model.

**Method:** with design weights \\d_i\\ (1 for data frames) and response
probabilities \\p_i\\, respondents get the weights \\d_i k_i / p_i\\.
The factors \\k_i \> 0\\ reproduce the population size and the auxiliary
means, and the response coefficients minimize an empirical likelihood
distance of \\k_i\\ from 1. With as many auxiliary variables as response
coefficients besides the intercept all \\k_i = 1\\, and the result
equals
[`method_calib`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_calib.md).
The mean is divided by the sum of the weights.

For data frames this is the estimator of Qin, Leung and Shao (2002). For
survey designs it is a design-weighted version in the spirit of Chen and
Sitter (1999) and Wu (2005).

**Auxiliary means**: if `auxiliary_means = NULL` they are estimated from
the sample, which needs `a` for nonrespondents. Data of respondents only
(no `NA` in the outcome) need `n_total` and `auxiliary_means`.

**Identification**: there must be at least as many linearly independent
auxiliary variables as response coefficients besides the intercept (`y`
has one of them). So `y ~ x1 | x1` is not identified, while
`y ~ x1 + x2 | x1` is. Without identification or without a solution the
estimate is `NA` with a warning.

**Several solutions:** the equations can have more than one, mostly with
a skewed outcome. The one found from response at random is used, with a
warning. `diagnostics$roots` has all of them.

**Standard errors:** `"linearization"` is analytic and includes the
estimation of the response model and of auxiliary means. With many
auxiliary variables and few respondents it is too small: with 8 extra
ones and 300 units by up to 17% in simulations. `"bootstrap"` resamples
rows, or uses replicate weights of the suggested package svrep for
survey designs. It is needed if weights are trimmed. It runs
sequentially unless a
[`future::plan()`](https://future.futureverse.org/reference/plan.html)
with several workers is set and future.apply is installed; the option
`nmar.bootstrap_apply` (`"auto"`, `"base"` or `"future"`) controls this.

## References

Qin, J., Leung, D., and Shao, J. (2002). Estimation with survey data
under nonignorable nonresponse or informative sampling. Journal of the
American Statistical Association, 97(457), 193-200.
[doi:10.1198/016214502753479338](https://doi.org/10.1198/016214502753479338)

Chen, J., and Sitter, R. R. (1999). A pseudo empirical likelihood
approach for the effective use of auxiliary information in complex
surveys. Statistica Sinica, 9, 385-406.

Wu, C. (2005). Algorithms and R codes for the pseudo empirical
likelihood method in survey sampling. Survey Methodology, 31(2),
239-243.

## See also

[`method_calib`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_calib.md),
[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md),
[`method_selection`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md)

## Examples

``` r
set.seed(1)
x1 <- rnorm(1000)
x2 <- rnorm(1000)
x3 <- rnorm(1000)
y <- 1 + x1 + x2 + x3 + rnorm(1000)
y[runif(1000) > plogis(1.5 - 0.5 * y)] <- NA
d <- data.frame(y, x1, x2, x3)
fit <- nmar(y ~ x1 + x2 + x3 | x1, d, method = method_el())
summary(fit)
#> NMAR Result
#> ------------
#> Estimator: empirical likelihood
#> Response model: logit, y + x1
#> Instruments: x2, x3
#> Respondents: 706 of 1000
#> Mean of respondents: 0.454932
#> Mean of y: 1.061434 (se 0.075459, 95% CI: 0.913537, 1.209332)
#> 
#> Response model:
#>              Estimate Std. Error   z value Pr(>|z|)
#> (Intercept)  1.811612   0.174556 10.378396  0.00000
#> y           -0.608298   0.078411 -7.757848  0.00000
#> x1           0.068407   0.107153  0.638405  0.52321
#> 
#> Test of the extra totals: J = 0.069, df = 1, p = 0.793

# Known population means
nmar(y ~ x1 + x2 + x3 | x1, d,
     method = method_el(auxiliary_means = c(x1 = 0, x2 = 0, x3 = 0)))
#> NMAR Result
#> ------------
#> Estimator: empirical likelihood
#> Response model: logit, y + x1
#> Instruments: x2, x3
#> Respondents: 706 of 1000
#> Mean of respondents: 0.454932
#> Mean of y: 1.074344 (se 0.051547, 95% CI: 0.973314, 1.175373)

if (requireNamespace("survey", quietly = TRUE)) {
  des <- survey::svydesign(ids = ~1, weights = rep(50, 1000), data = d)
  nmar(y ~ x1 + x2 + x3 | x1, des, method = method_el())
}
#> NMAR Result
#> ------------
#> Estimator: empirical likelihood
#> Response model: logit, y + x1
#> Instruments: x2, x3
#> Respondents: 706 of 1000
#> Population size: 50000 (sum of weights)
#> Mean of respondents: 0.454932
#> Mean of y: 1.061434 (se 0.075516, 95% CI: 0.913246, 1.209622)
```
