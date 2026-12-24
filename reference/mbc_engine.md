# Multiple bias calibration engine for NMAR

Empirical likelihood with several response models (Cho, Kim and Qiu,
2025). The mean is consistent if one of them is correct. Use it with
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

## Usage

``` r
mbc_engine(
  validation,
  also = NULL,
  link = c("logit", "probit", "cloglog"),
  bootstrap_reps = 200,
  control = list()
)
```

## Arguments

- validation:

  Data frame with the outcome and all covariates observed.

- also:

  One-sided formula or list of formulas: the other response models. The
  outcome, if a model contains it, is written as in the main formula.

- link:

  Link of the response model: `"logit"`, `"probit"` or `"cloglog"`.

- bootstrap_reps:

  Number of bootstrap samples; 0 for no standard error.

- control:

  List with any of `maxit` (iterations), `tol` (tolerance) and `n_gh`,
  `n_gl` (points of the numerical integration).

## Value

An engine object for
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

## Details

**Formula:** `y ~ a | b`. The first response model contains `y`, which
is `NA` for nonrespondents, and `b`; others are given in `also`. The
outcome model contains `a` and `b`.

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

[`calib_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/calib_engine.md),
[`tilt_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/tilt_engine.md)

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
eng <- mbc_engine(validation = sim(100), also = list(~ x1 + y, ~ x1 + x2),
                  bootstrap_reps = 20)
nmar(y ~ x1 | x2, d, engine = eng)
#> NMAR Result
#> ------------
#> Estimator: multiple bias calibration
#> Response model: logit, y + x2
#> Instruments: x1
#> Respondents: 681 of 1000
#> Mean of respondents: 0.521768
#> Mean of y: 0.801120 (se 0.136137, 95% CI: 0.534295, 1.067944)
```
