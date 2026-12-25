# Induced logistic regression engine for NMAR

Constructs an engine configuration for the induced logistic regression
estimator of Li, Qin and Liu. Use it with
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
via `engine = induced_logit_engine(...)`.

## Usage

``` r
induced_logit_engine(
  variance_method = c("none", "bootstrap"),
  bootstrap_reps = 500,
  standardize = FALSE,
  control = list(),
  on_failure = c("return", "error"),
  survey_design_policy = c("strict", "warn"),
  keep_fits = FALSE
)
```

## Arguments

- variance_method:

  Character; one of `"none"` or `"bootstrap"`.

- bootstrap_reps:

  Integer; number of bootstrap replicates when
  `variance_method = "bootstrap"`.

- standardize:

  Logical; if `TRUE`, internally standardizes (centers/scales) the
  outcome-model and missingness-model design matrices for numerical
  stability. This is implemented as a reparameterization; point
  estimates and fitted values are invariant up to numerical tolerance.

- control:

  A list of control parameters for the missingness-model GLM fit. This
  is forwarded to
  [`stats::glm.control()`](https://rdrr.io/r/stats/glm.control.html).
  Common entries include `maxit` and `epsilon`. This affects only the
  missingness-model estimation step.

- on_failure:

  Character; `"return"` (default) gives a warning with the reason and a
  result object with `NA` on error, `"error"` stops.

- survey_design_policy:

  Character; one of `"strict"` or `"warn"`. Controls how the survey path
  handles design features that are outside the paper and beyond the
  weight-only pseudo-likelihood extension used by this implementation
  (for example PPS/FPC or multistage probabilities). `"strict"` fails
  fast; `"warn"` proceeds with a warning.

- keep_fits:

  Logical; if `TRUE`, stores internal fit objects in `result$extra$raw`
  for debugging. Default `FALSE` keeps result objects lighter-weight.

## Value

An engine object of class
`c("nmar_engine_induced_logit","nmar_engine")`.

## Details

This engine supports IID `data.frame` inputs and `survey.design` inputs
from the suggested survey package. The outcome is assumed to be missing
for nonrespondents (`NA` indicates nonresponse). All covariates used in
either model must be fully observed for all sampled units.

The estimator fits:

1.  An outcome regression on respondents to estimate \\E(Y \mid X=x,
    R=1)\\.

2.  An induced logistic regression for the response indicator \\R\\ on
    \\x_1\\ and \\\hat{\mu}(x)\\.

It then estimates the population mean \\\tau = E(Y)\\ using stabilized
exponential tilt moment calculations.

**Assumptions:**

- Among respondents, \\Y = \mu(x) + \varepsilon\\ with \\\varepsilon\\
  independent of \\x\\. With an error variance that depends on \\x\\ the
  estimate can be far off, and nothing in the output shows it: check the
  residuals of the outcome regression. A binary outcome cannot satisfy
  the assumption and gives a warning.

- This method is not doubly robust. Misspecifying either the outcome
  regression \\\mu(x;\xi)\\ or the response model can bias \\\hat\tau\\.

- Step 1 is implemented as a linear regression on respondents (IID:
  [`stats::lm.fit`](https://rdrr.io/r/stats/lmfit.html); survey:
  [`survey::svyglm`](https://rdrr.io/pkg/survey/man/svyglm.html)).

- Identification and numerical stability can be weak when
  \\\hat{\mu}(x)\\ is (nearly) collinear with the \\x_1\\ design matrix.
  The implementation fails fast on rank deficiency and extreme
  ill-conditioning.

- The survey-design path is a weight-based pseudo-likelihood extension
  of the IID estimator and is not derived in Li, Qin and Liu. Proceed
  with caution for designs that require probability- or FPC-based
  handling beyond analysis weights.

**Formula interface:** `y_miss ~ mu_covariates | x1_covariates`. The
first block specifies the outcome regression; the second specifies the
missingness predictors \\x_1\\. If `|` is omitted, the missingness block
defaults to `| 1`.

**Parameterization:** The paper writes the response model as \$\$\Pr(R=1
\mid x, y) = 1 / (1 + \exp\\\alpha_0 + x_1^T \beta + \gamma y\\).\$\$
This implementation fits a standard logit GLM for \\Pr(R=1 \mid x)\\
with linear predictor \\b_0 + b\_{x_1}^T x_1 + b\_{\mu} \hat{\mu}(x)\\.
Paper parameters correspond to the negation of fitted GLM coefficients;
diagnostics report `gamma_hat_paper = -b_mu`, where \\b\_\mu\\ is the
fitted GLM coefficient on \\\hat{\mu}(x)\\.

**Survey designs:** The paper is an IID development. For `survey.design`
inputs, this engine uses design-weighted estimating equations via
[`survey::svyglm`](https://rdrr.io/pkg/survey/man/svyglm.html).
Calibrated and post-stratified designs are rejected. For other design
features that go beyond analysis weights,
`survey_design_policy = "strict"` fails fast and `"warn"` proceeds with
a warning.

**Variance**: The induced logit engine supports bootstrap standard
errors via `variance_method = "bootstrap"` or can skip variance with
`variance_method = "none"`.

Standard errors of the response coefficients come from the stacked
equations of both steps, so they include the estimation of
\\\hat{\mu}(x)\\.

Bootstrap uses no additional packages for IID resampling, and will run
sequentially by default. If the suggested `future.apply` package is
installed, IID bootstrap can use
[`future.apply::future_lapply()`](https://future.apply.futureverse.org/reference/future_lapply.html)
according to the user's
[`future::plan()`](https://future.futureverse.org/reference/plan.html)
for parallel execution. Bootstrap backend is controlled by the package
option `nmar.bootstrap_apply`:

- `"auto"`:

  (default) Use [`base::lapply()`](https://rdrr.io/r/base/lapply.html)
  unless the current future plan has more than one worker, in which case
  use
  [`future.apply::future_lapply()`](https://future.apply.futureverse.org/reference/future_lapply.html)
  if available.

- `"base"`:

  Always use [`base::lapply()`](https://rdrr.io/r/base/lapply.html),
  even if `future.apply` is installed.

- `"future"`:

  Always use
  [`future.apply::future_lapply()`](https://future.apply.futureverse.org/reference/future_lapply.html).

For `survey.design` inputs, replicate-weight bootstrap requires the
suggested packages `survey` and `svrep`.

**Numerical stability:** When computing exponential tilt moment terms,
this implementation uses max-shift (log-sum-exp) stabilization to avoid
overflow and underflow. Setting `standardize = TRUE` additionally
centers and scales design matrices as a reparameterization.

## References

Li, P., Qin, J., and Liu, Y. (2023). Instability of Inverse Probability
Weighting Methods and a Remedy for Nonignorable Missing Data.
Biometrics, 79(4), 3215-3226.
[doi:10.1111/biom.13881](https://doi.org/10.1111/biom.13881)

## See also

[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md),
[`summary.nmar_result`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/summary.nmar_result.md),
[`coef.nmar_result`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/coef.nmar_result.md),
[`vignette("tutorial_induced_logit")`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/articles/tutorial_induced_logit.md)

## Examples

``` r
set.seed(1)
n <- 300
x1 <- rnorm(n)
x2 <- rnorm(n)
y <- 1 + 0.5 * x1 - 0.25 * x2 + rnorm(n)

# Nonignorable missingness: response depends on the possibly missing outcome
p <- plogis(-0.4 + 0.15 * y + 0.2 * x1)
r <- rbinom(n, 1, p)
if (all(r == 1L)) r[1] <- 0L
if (all(r == 0L)) r[1] <- 1L

df <- data.frame(y_miss = ifelse(r == 1L, y, NA_real_), x1 = x1, x2 = x2)

eng <- induced_logit_engine(variance_method = "none", standardize = TRUE, on_failure = "error")
fit <- nmar(y_miss ~ x1 + x2 | x1, data = df, engine = eng)
summary(fit)
#> NMAR Model Summary
#> =================
#> y_miss mean: 0.713618
#> Converged: TRUE 
#> Variance method: none 
#> Variance notes: Variance skipped (variance_method='none') 
#> Total units: 300 
#> Respondents: 131 
#> Call: nmar(y_miss ~ x1 + x2 | x1, data = <data.frame: N=300>, engine = induced_logistic)
#> 
#> Induced-logit diagnostics:
#>   eta_hat: 0.436667 
#>   mu_bar: 0.973377 
#>   M2/M1: -0.461109 
#>   gamma (paper): -0.413434 
#>   alpha0 (paper; derived): 0.596284 
#> 
#> Missingness-model coefficients (GLM, logit Pr(R=1|x)):
#>   Note: paper parameters have the opposite sign; gamma_paper = -coef(mu_hat).
#>              Estimate Std. Error   z value Pr(>|z|)
#> (Intercept) -0.693006   0.482937 -1.434983 0.151292
#> x1           0.440581   0.273384  1.611581 0.107053
#> mu_hat       0.413434   0.496968  0.831912 0.405458
#> 
#> Gamma (paper; = -coef(mu_hat)): -0.413434

# Survey design usage
if (requireNamespace("survey", quietly = TRUE)) {
  des <- survey::svydesign(ids = ~1, weights = ~1, data = df)
  fit_svy <- nmar(y_miss ~ x1 + x2 | x1, data = des, engine = eng)
  summary(fit_svy)
}
#> NMAR Model Summary
#> =================
#> y_miss mean: 0.713618
#> Converged: TRUE 
#> Variance method: none 
#> Variance notes: Variance skipped (variance_method='none') 
#> Total units: 300 
#> Respondents: 131 
#> Call: nmar(y_miss ~ x1 + x2 | x1, data = <survey.design: N=300>, engine = induced_logistic)
#> 
#> Induced-logit diagnostics:
#>   eta_hat: 0.436667 
#>   mu_bar: 0.973377 
#>   M2/M1: -0.461109 
#>   gamma (paper): -0.413434 
#>   alpha0 (paper; derived): 0.596284 
#> 
#> Missingness-model coefficients (GLM, logit Pr(R=1|x)):
#>   Note: paper parameters have the opposite sign; gamma_paper = -coef(mu_hat).
#>              Estimate Std. Error   t value Pr(>|t|)
#> (Intercept) -0.693006   0.483743 -1.432590 0.153020
#> x1           0.440581   0.273841  1.608893 0.108695
#> mu_hat       0.413434   0.497798  0.830525 0.406905
#> 
#> Gamma (paper; = -coef(mu_hat)): -0.413434
```
