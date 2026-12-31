# Selection models

Combines a response model with a model for the outcome of the full
sample, by calibration (Pfeffermann and Sikov, 2011), by maximum
likelihood, or as the selection model of Heckman (1979). Use it with
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

## Usage

``` r
method_selection(
  estimator = c("calibration", "likelihood", "heckman"),
  imputation = estimator == "heckman",
  link = c("logit", "probit", "cloglog"),
  family = stats::gaussian(),
  totals = NULL,
  informative = NULL,
  variance = NULL,
  control = list()
)
```

## Arguments

- estimator:

  `"calibration"`, `"likelihood"` or `"heckman"`.

- imputation:

  Mean with imputed values for nonrespondents? By default only for
  `estimator = "heckman"`. See Details.

- link:

  Link of the response model; always `"probit"` for
  `estimator = "heckman"`.

- family:

  Family of the outcome model, as in
  [`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md).

- totals:

  Population totals for `estimator = "calibration"`, see
  [`method_calib`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_calib.md).

- informative:

  Use the survey weights to fit the outcome model? By default only for
  the likelihood estimators.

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

**Formula:** `y ~ a | b`. The response probability depends on `y`, which
is `NA` for nonrespondents, and on the covariates `b`. The outcome model
contains `a` and `b`, for `"heckman"` only `a`. The covariate on one
side only (instrument) can be categorical or a nonlinear term, see
Identification in
[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md).

**Estimators:**

- `"calibration"`:

  reproduces the totals of `b` and of the outcome model's prediction.
  The nonrespondents' covariates are not needed if `totals` are given,
  and
  [`nmar_impute`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_impute.md)
  can impute them. Needs a covariate only left of `|`.

- `"likelihood"`:

  maximises the likelihood of respondents and nonrespondents, whose
  covariates are needed. Needs a covariate only left of `|`.

- `"heckman"`:

  normal outcome with a probit link. Response depends on the residual of
  the outcome model, not on `y` itself, so it is a different model from
  `"likelihood"` unless all covariates of `a` are in `b`. Needs a
  covariate only right of `|`.

**Mean.** By default respondents are weighted by the inverse of their
response probability. With `imputation = TRUE` respondents keep their
values and nonrespondents get a prediction from the outcome model.
Imputation relies more on that model: with skewed errors (n = 2000,
logit link) its intervals covered the true mean in 38–51% of simulated
samples, those of the weighted mean in 90–95%. With normal errors both
were equally precise.

For `"heckman"` imputation is the default. With its probit link the
inverse response probabilities have heavy tails, and the weighted mean
is imprecise with standard errors that are too small: in data from
Heckman's model (n = 1000, correlation 0.5, 1000 samples) its standard
deviation was 0.111, the mean standard error 0.085 and the coverage of
95% intervals 91%; with imputation 0.070, 0.071 and 96%.

**Assumptions:**

- The response model is correct.

- `"calibration"`: instruments do not affect response given `y` and `b`.
  The weighted mean does not need a correct distribution of the outcome.

- `"likelihood"` and `"heckman"`: the outcome model is correct,
  including its distribution.

## References

Pfeffermann, D., and Sikov, A. (2011). Imputation and estimation under
nonignorable nonresponse in household surveys with missing covariate
information. Journal of Official Statistics, 27(2), 181–209.

Heckman, J. J. (1979). Sample selection bias as a specification error.
Econometrica, 47(1), 153–161.
[doi:10.2307/1912352](https://doi.org/10.2307/1912352)

## See also

[`method_calib`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_calib.md),
[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)

Tools for the result:
[`nmar_diagnostics`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md),
[`nmar_weak_ci`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_weak_ci.md),
[`nmar_sensitivity`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_sensitivity.md),
[`nmar_bias`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_bias.md),
[`nmar_gof`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_gof.md),
[`nmar_select`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_select.md),
[`nmar_impute`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_impute.md),
[`nmar_replicate`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_replicate.md),
[`nmar_boot`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_boot.md)

## Examples

``` r
set.seed(1)
x1 <- rnorm(1000)
x2 <- rnorm(1000)
y <- 1 + x1 + x2 + rnorm(1000)
y[runif(1000) > plogis(1.5 - 0.5 * y)] <- NA
nmar(y ~ x1 + x2 | x2, data.frame(y, x1, x2), method = method_selection())
#> NMAR Result
#> ------------
#> Estimator: selection model, calibration
#> Response model: logit, y + x2
#> Instruments: x1
#> Respondents: 681 of 1000
#> Mean of respondents: 0.521768
#> Mean of y: 1.031109 (se 0.072586, 95% CI: 0.888844, 1.173374)
```
