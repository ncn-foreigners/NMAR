# Induced Logistic Regression

``` r

library(NMAR)
```

`method = "induced_logit"` estimates a mean when response depends on the
outcome itself, with the two steps of Li, Qin and Liu (2023):

1.  A linear regression of the outcome on the covariates, fitted to the
    respondents. It gives \hat\mu(x) for all units.
2.  A logistic regression of the response indicator on \hat\mu(x) and
    the covariates of the response model.

The mean follows from both models and is computed without weights, which
avoids very large weights. The equations are in the article [Induced
Logistic Regression Theory for
NMAR](https://ncn-foreigners.ue.poznan.pl/NMAR/articles/induced_logit_theory.html).

**Assumptions**

- Both models are correct. An error in one of them can bias the mean.
- Among respondents the errors of the linear regression do not depend on
  the covariates. The output does not show a violation: check the
  residuals. A binary outcome cannot satisfy this assumption.
- The covariates are known for all units.

## Formula

`y ~ a | b`

- `y` is the outcome, `NA` for nonrespondents. It must be a variable of
  the data: compute `log(y)` before.
- `a`, left of `|`: covariates of the linear regression.
- `b`, right of `|`: covariates of the response model. The outcome is
  always in the response model; you can write it, `y ~ a | y + b`.
- Covariates of the response model usually belong to the linear
  regression too: `y ~ x1 + x2 | x1`.
- **Instrument**: a covariate that stands only left of `|`. It is
  related to `y`, but does not affect response given `y` and `b`.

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

fit <- nmar(y ~ x1 + x2 | x1, data = dat, method = "induced_logit")
summary(fit)
#> NMAR Model Summary
#> =================
#> y mean: 1.003306
#> Converged: TRUE 
#> Variance method: none 
#> Variance notes: Variance skipped (variance_method='none') 
#> Total units: 1500 
#> Respondents: 915 
#> Call: nmar(y ~ x1 + x2 | x1, data = <data.frame: N=1500>, method = "induced_logit")
#> 
#> Induced-logit diagnostics:
#>   eta_hat: 0.610000 
#>   mu_bar: 0.887872 
#>   M2/M1: 0.295984 
#>   gamma (paper): 0.455849 
#>   alpha0 (paper; derived): -0.938769 
#> 
#> Missingness-model coefficients (GLM, logit Pr(R=1|x)):
#>   Note: paper parameters have the opposite sign; gamma_paper = -coef(mu_hat).
#>              Estimate Std. Error   z value Pr(>|z|)
#> (Intercept)  0.871288   0.084596 10.299356 0.000000
#> x1           0.297177   0.065384  4.545064 0.000005
#> mu_hat      -0.455849   0.067305 -6.772867 0.000000
#> 
#> Gamma (paper; = -coef(mu_hat)): 0.455849

c(all_units = mean(y), respondents = mean(dat$y, na.rm = TRUE), induced_logit = fit$y_hat)
#>     all_units   respondents induced_logit 
#>     1.0031385     0.7719791     1.0033057
```

- `eta_hat` is the response rate, `mu_bar` the mean of \hat\mu(x) for
  all units. The estimate is `mu_bar` plus the share of nonrespondents
  times `M2/M1`, the mean error of nonrespondents.
- `gamma` is the effect of the outcome in the paper, where a positive
  value means that response falls with the outcome. It is the
  coefficient of `mu_hat` with the opposite sign. `alpha0` is the
  intercept of the response model of the paper.
- [`coef()`](https://rdrr.io/r/stats/coef.html) and
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) give the
  coefficients and the response probabilities given the covariates.
  There are no weights.

## Standard errors

There is no analytic standard error of the mean. Use the bootstrap, with
several hundred samples in an analysis and
[`set.seed()`](https://rdrr.io/r/base/Random.html) to reproduce it:

``` r

set.seed(2)
boot <- nmar(y ~ x1 + x2 | x1, data = dat,
             method = method_induced_logit(variance_method = "bootstrap",
                                           bootstrap_reps = 200))
se(boot)
#> [1] 0.04343271
confint(boot)
#>       2.5 %   97.5 %
#> y 0.9181792 1.088432
```

The bootstrap runs in parallel if `future.apply` is installed and a
[`future::plan()`](https://future.futureverse.org/reference/plan.html)
with several workers is set.

## Weak instruments

The second step needs a \hat\mu(x) that is not a linear combination of
the covariates `b`. Without an instrument this holds only if \hat\mu(x)
is not linear in them. The condition number of the second step shows how
close they are. In the first example it is small:

``` r

fit$diagnostics$response_model_condition_number
#> [1] 4.888868
```

In the next data `x2` hardly affects the outcome, and there are only 400
units:

``` r

set.seed(123)
n2 <- 400
weak <- data.frame(x1 = rnorm(n2), x2 = rnorm(n2))
y2 <- 1.5 + 0.7 * weak$x1 - 0.2 * weak$x2 + rnorm(n2)
p <- plogis(-0.7 + 0.25 * scale(y2)[, 1] + 0.15 * weak$x1)
weak$y <- ifelse(rbinom(n2, 1, p) == 1, y2, NA)

fit_weak <- nmar(
  y ~ x1 + x2 | x1, data = weak,
  method = method_induced_logit(variance_method = "bootstrap", bootstrap_reps = 200)
)
fit_weak$diagnostics$response_model_condition_number
#> [1] 84.99116
c(all_units = mean(y2), respondents = mean(weak$y, na.rm = TRUE),
  induced_logit = fit_weak$y_hat)
#>     all_units   respondents induced_logit 
#>     1.5545442     1.8299692     0.4224357
confint(fit_weak)
#>       2.5 %   97.5 %
#> y -1.140972 1.985843
```

The estimate is farther from the truth than the mean of respondents, and
the interval is very wide. Such data cannot correct the bias of
nonresponse. In 90% of 200 samples of this kind the error of the
estimate was between -1.1 and 1.0. Their condition numbers were between
22 and 184.

[`nmar_diagnostics()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md)
and the other tools do not work with this method. To check the
instrument, fit the same formula with `method = "calib"` and use them
there.

## Sampling weights and survey designs

Weights are given in `weights`, a complex sample as a design of the
`survey` package. This is an extension of the package: the paper assumes
independent units.

``` r

nmar(y ~ x1 + x2 | x1, data = dat, method = "induced_logit", weights = w)
#> Call: nmar(y ~ x1 + x2 | x1, data = <data.frame: N=3004.53>, method = "induced_logit", weights = w)
#> 
#> NMAR Result
#> ------------
#> y mean: 0.983841
#> Converged: TRUE 
#> Variance method: none 
#> Estimator: induced_logistic 
#> Sample size: 3004.535 (respondents: 915)
#> 
#> Method: Induced Logistic Regression (induced_logistic)
#> Response rate (eta_hat): 0.613684
#> Gamma (paper; = -coef(mu_hat)): 0.426777
#> Alpha0 (paper; derived): -0.915025
#> M2/M1: 0.268250
```

The bootstrap then uses replicate weights and needs the package `svrep`:

``` r

set.seed(3)
design <- survey::svydesign(ids = ~1, weights = ~w, data = dat)
fit_svy <- nmar(
  y ~ x1 + x2 | x1, data = design,
  method = method_induced_logit(variance_method = "bootstrap", bootstrap_reps = 50)
)
se(fit_svy)
#> [1] 0.04448691
```

The estimate uses only the weights of a design, the bootstrap also its
strata and clusters. Calibrated and post-stratified designs are errors.
Finite population corrections, sampling with unequal probabilities
without replacement and sampling in several stages are errors by
default. With `survey_design_policy = "warn"` they are ignored with a
warning:

``` r

dat$size <- 5000
design_fpc <- survey::svydesign(ids = ~1, weights = ~w, fpc = ~size, data = dat)
fit_fpc <- nmar(y ~ x1 + x2 | x1, data = design_fpc,
                method = method_induced_logit(survey_design_policy = "warn"))
#> Warning: induced-logit survey path: induced-logit survey implementation assumes weight-based estimating equations.
#>   Detected design features: FPC.
#>   These features can require additional probability/FPC handling beyond analysis weights.
fit_fpc$y_hat
#> [1] 0.9838413
```

## If something goes wrong

Without an estimate the result is `NA`, with a warning that gives the
reason. `on_failure = "error"` stops instead.

| Message | Meaning |
|----|----|
| covariates must be fully observed | a covariate has missing values |
| factor levels must be observed among respondents | a category has no respondents; merge it with another one |
| Outcome regression has NA coefficients | the covariates of the linear regression are linearly dependent among respondents |
| design matrix is rank deficient | \hat\mu(x) is a linear combination of the covariates `b`: there is no instrument |
| nearly non-identifiable (extreme conditioning) | the instrument is almost unrelated to the outcome |
| did not converge | the logistic regression needs more iterations, `control = list(maxit = 100)`, or fewer covariates |

`standardize = TRUE` scales the covariates internally. It does not
change the estimates, but helps if their units are very different.

## Reference

Li, P., Qin, J., and Liu, Y. (2023). Instability of Inverse Probability
Weighting Methods and a Remedy for Nonignorable Missing Data.
Biometrics, 79(4), 3215-3226. <https://doi.org/10.1111/biom.13881>
