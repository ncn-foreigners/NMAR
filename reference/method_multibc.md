# Multiple bias calibration

Empirical likelihood with several response models (Cho, Kim and Qiu,
2025). The mean is consistent if one of them is correct. Use it with
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

## Usage

``` r
method_multibc(
  response,
  validation,
  outcome = NULL,
  link = "logit",
  bootstrap_reps = 200,
  control = list()
)
```

## Arguments

- response:

  List of response models, one-sided formulas such as
  `list(~ y + x1, ~ y + x2)`. The outcome is written as in the main
  formula; a model without it means response at random. Names of the
  list are used in results.

- validation:

  Data frame with the outcome and all covariates observed.

- outcome:

  One-sided formula with the covariates of the outcome model; by default
  those of the main formula.

- link:

  `"logit"`, `"probit"` or `"cloglog"`, or a vector with one link for
  each response model.

- bootstrap_reps:

  Number of bootstrap samples; 0 for no standard error.

- control:

  List with any of `maxit` (iterations, default 100), `tol` (tolerance,
  default 1e-10, at most 1e-8) and `n_gh`, `n_gl` (points of the
  numerical integration).

## Value

An object for the argument `method` of
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

## Details

**Formula:** `y ~ a`, without `|`: `y` is `NA` for nonrespondents and
the weights reproduce the sample means of the covariates `a`. All
response models are in `response`. Those with `y` are estimated by
calibration to `a`, so `a` must have at least one covariate that is not
in them (instrument).

**Assumptions:**

- Units are independent and identically distributed: survey designs are
  not supported.

- One of the response models is correct.

- All response models have the correct mean response rate. This is
  achieved with a normal outcome model for the full population, so the
  protection against wrong response models holds as far as the outcome
  model is correct.

- `validation` is a sample from the same population without nonresponse.

Standard errors come from a bootstrap of all steps. Use
[`set.seed()`](https://rdrr.io/r/base/Random.html) to reproduce them.

## References

Cho, S., Kim, J. K., and Qiu, Y. (2025). Multiple bias calibration for
valid statistical inference under nonignorable nonresponse. Biometrics,
81(2), ujaf044.
[doi:10.1093/biomtc/ujaf044](https://doi.org/10.1093/biomtc/ujaf044)

## See also

[`method_multirobust`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_multirobust.md),
[`method_calib`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_calib.md),
[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)

## Examples

``` r
set.seed(1)
sim <- function(n) {
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  d$y <- 1 + d$x1 + d$x2 + rnorm(n)
  d
}
d <- sim(1000)
d$y[runif(1000) > plogis(1.5 - 0.5 * d$y)] <- NA
eng <- method_multibc(response = list(main = ~ y + x2, other = ~ y + x1, mar = ~ x1 + x2),
                  validation = sim(100), bootstrap_reps = 20)
nmar(y ~ x1 + x2, d, method = eng)
#> NMAR Result
#> ------------
#> Estimator: multiple bias calibration
#> Respondents: 681 of 1000
#> Mean of respondents: 0.521768
#> Mean of y: 0.801120 (se 0.136137, 95% CI: 0.534295, 1.067944)
#> Response models:
#>   main: y + x2 (logit)
#>   other: y + x1 (logit)
#>   mar: x1 + x2 (logit)
```
