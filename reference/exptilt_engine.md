# Exponential tilting engine for NMAR

Constructs a configuration for the exponential tilting estimator under
nonignorable nonresponse. The estimator solves \\S_2(\boldsymbol{\phi},
\hat{\boldsymbol{\gamma}}) = 0,\\ using nleqslv to apply EM algorithm.

## Usage

``` r
exptilt_engine(
  standardize = FALSE,
  on_failure = c("return", "error"),
  variance_method = c("bootstrap", "none"),
  bootstrap_reps = 50,
  supress_warnings = FALSE,
  control = list(),
  family = c("logit", "probit"),
  y_dens = c("normal", "lognormal", "exponential", "binomial"),
  stopping_threshold = 1e-06,
  sample_size = 1e+05,
  exact = FALSE
)
```

## Arguments

- standardize:

  logical; standardize the covariates (never the outcome) for numerical
  stability. Estimates do not change. Default `FALSE`.

- on_failure:

  character; what to do when the solver finds no solution: `"return"`
  gives a warning and `NA` for the estimate and the coefficients,
  `"error"` stops

- variance_method:

  character; one of `"bootstrap"`, or `"none"`.

- bootstrap_reps:

  integer; number of bootstrap replicates when
  `variance_method = "bootstrap"` (default 50). Few replicates give an
  unstable standard error.

- supress_warnings:

  Logical; suppress variance-related warnings.

- control:

  Named list of control parameters passed to
  [`nleqslv::nleqslv`](https://bertcarnell.github.io/nleqslv/reference/nleqslv.html).
  Common parameters include:

  - `maxit`: Maximum number of iterations (default: 150)

  - `method`: Solver method - `"Newton"` or `"Broyden"` (default:
    `"Newton"`)

  - `global`: Global strategy - `"dbldog"`, `"pwldog"`, `"qline"`,
    `"gline"`, `"hook"`, or `"none"` (default: `"dbldog"`)

  - `xtol`: Tolerance for relative error in solution (default: 1e-8)

  - `ftol`: Tolerance for function value (default: `stopping_threshold`)

  - `btol`: Tolerance for backtracking (default: 0.01)

  - `allowSingular`: Allow singular Jacobians (default: `FALSE`)

  See
  [`?nleqslv::nleqslv`](https://bertcarnell.github.io/nleqslv/reference/nleqslv.html)
  for full details.

- family:

  character; response model family, either `"logit"` or `"probit"`, or a
  family object created by
  [`logit_family()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/logit_family.md)
  /
  [`probit_family()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/probit_family.md).

- y_dens:

  Outcome density model (`"normal"`, `"lognormal"`, `"exponential"`, or
  `"binomial"`).

- stopping_threshold:

  Numeric; tolerance for the largest component of the score for centred
  covariates, divided by the sum of weights and by the standard
  deviation of the covariate (default `1e-6`). Values above `1e-4` are
  reduced to it with a warning.

- sample_size:

  Integer; the largest number of rows that is used (default 100000).
  From larger data a random sample of this size is drawn, with the same
  share of respondents. A message tells when this happens. The standard
  error is then that of the subsample.

- exact:

  logical; `TRUE` always uses the outcomes of all respondents in the
  expectations of nonrespondents, see Details. This needs more time and
  memory. Default `FALSE`.

## Value

An engine object of class `c("nmar_engine_exptilt","nmar_engine")`. This
is a configuration list; it is not a fit. Pass it to
[nmar](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

## Details

**Formula interface:** `y ~ outcome_covariates | response_covariates`.
The response model contains `y` and the covariates right of `|`. The
outcome density among respondents contains the covariates of both
blocks, and a covariate may stand in both. At least one covariate should
stand only left of `|`: it is the instrument (nonresponse instrumental
variable), related to `y` but not to response given `y` and the response
covariates. Without it the model is identified only by the assumed form
of the density, and a warning is given.

The method is a propensity score adjustment for nonresponse that is not
missing at random (NMAR). It uses Maximum Likelihood Estimation (MLE),
basing the likelihood on the observed part of the sample
(\\f(\boldsymbol{Y}\_i \| \delta_i = 1, \boldsymbol{X}\_i)\\). This
model can be checked with the data of respondents, and it must be
correct: a wrong one biases the response model and the mean.
[`tilt_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/tilt_engine.md)
has analytic standard errors and, for a normal outcome with a logit
link, the score of Morikawa and Kim (2021), which does not need a
correct outcome model. The propensity score is estimated by assuming an
instrumental variable (\\X_2\\) that is independent of the response
status given other covariates and the study variable. Estimator
calculates fractional imputation weights \\w_i\\. The final estimator is
a weighted average, where the weights are the inverse of the estimated
response probabilities \\\hat{\pi}\_i\\, satisfying the estimating
equation: \$\$ \sum\_{i \in \mathcal{R}}
\frac{\boldsymbol{g}(\boldsymbol{Y}\_i, \boldsymbol{X}\_i ;
\boldsymbol{\theta})}{\hat{\pi}\_i} = 0, \$\$ where \\\mathcal{R}\\ is
the set of observed respondents.

**Large samples.** The expected score of each nonrespondent is a
weighted mean over the outcomes of all respondents. If the numbers of
nonrespondents and of distinct outcomes multiply to more than one
million, and in bootstrap samples, the outcomes are replaced by a grid
of points. This approximation is an addition of this package and not
part of Riddles, Kim and Im (2016). Every outcome is shared between its
four nearest points by cubic interpolation, which keeps the total weight
and the first three moments. For a normal outcome the step is 1/15 of
the residual standard deviation of the outcome model; for a log-normal
or exponential outcome the points are denser at small outcomes. In 144
simulated samples of 3000 units this changed the mean by at most 0.00002
standard deviations of the outcome. The interpolation is not accurate
for nonrespondents very far from the outcomes of respondents (about 20
residual standard deviations). The engine checks this at the solution
and then uses a finer grid or all outcomes. Formulas:
[`vignette("exptilt_theory", package = "NMAR")`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/articles/exptilt_theory.md).
`diagnostics$grid_points` of the result contains the number of points.

## References

Minsun Kim Riddles, Jae Kwang Kim, Jongho Im A
Propensity-score-adjustment Method for Nonignorable Nonresponse *Journal
of Survey Statistics and Methodology*, Volume 4, Issue 2, June 2016,
Pages 215–245.

## Examples

``` r
# \donttest{
generate_test_data <- function(
  n_rows = 500,
  n_cols = 1,
  case = 1,
  x_var = 0.5,
  eps_var = 0.9,
  a = 0.8,
  b = -0.2
) {
# Generate X variables - fixed to match comparison
  X <- as.data.frame(replicate(n_cols, rnorm(n_rows, 0, sqrt(x_var))))
  colnames(X) <- paste0("x", 1:n_cols)

# Generate Y - fixed coefficients to match comparison
  eps <- rnorm(n_rows, 0, sqrt(eps_var))
  if (case == 1) {
# Use fixed coefficient of 1 for all x variables to match: y = -1 + x1 + epsilon
    X$Y <- as.vector(-1 + as.matrix(X) %*% rep(1, n_cols) + eps)
  }
  else if (case == 2) {
    X$Y <- -2 + 0.5 * exp(as.matrix(X) %*% rep(1, n_cols)) + eps
  }
  else if (case == 3) {
    X$Y <- -1 + sin(2 * as.matrix(X) %*% rep(1, n_cols)) + eps
  }
  else if (case == 4) {
    X$Y <- -1 + 0.4 * as.matrix(X)^3 %*% rep(1, n_cols) + eps
  }

  Y_original <- X$Y

# Missingness mechanism - identical to comparison
  pi_obs <- 1 / (1 + exp(-(a + b * X$Y)))

# Create missing values
  mask <- runif(nrow(X)) > pi_obs
  mask[1] <- FALSE # Ensure at least one observation is not missing
  X$Y[mask] <- NA

  return(list(X = X, Y_original = Y_original))
}
res_test_data <- generate_test_data(n_rows = 500, n_cols = 1, case = 1)
x <- res_test_data$X

exptilt_config <- exptilt_engine(
  y_dens = 'normal',
  standardize = FALSE,
  family = 'logit',
  bootstrap_reps = 5
)
formula = Y ~ x1
res <- nmar(formula = formula, data = x, engine = exptilt_config, trace_level = 1)
#> [STEP-1] ============================================================ 
#> [STEP-1]   EXPTILT ESTIMATION STARTED 
#> [STEP-1] ============================================================ 
#> [INFO] Running with trace_level = 1 | For more detailed output, use trace_level = 2. Available trace_level = c(1,2,3) 
#> [INFO] Formula: Y ~ x1 
#> [INFO]  
#> [INFO] -- DATA SUMMARY -- 
#> [INFO]   Total observations:      500 
#> [INFO]   Respondents:             378 (75.6%) 
#> [INFO]   Non-respondents:         122 (24.4%) 
#> [INFO]  
#> [INFO] -- CONDITIONAL DENSITY ESTIMATION -- 
#> [INFO]   Selected distribution:   normal 
#> [INFO]  
#> [INFO] -- NONLINEAR SOLVER (nleqslv) -- 
#> [INFO]   Solving... 
#> [INFO]  
#> [INFO]   OK Converged 
#> [INFO]   Iterations:               4 
#> [INFO]  
#> [INFO] -- VARIANCE ESTIMATION (Bootstrap) -- 
#> [INFO]   Bootstrap replications:   5 
#> [INFO]   OK Bootstrap complete 
#> [INFO]   Standard error:           0.022033 
#> [INFO]  
#> [RESULT] ============================================================ 
#> [RESULT]   ESTIMATION COMPLETE 
#> [RESULT] ============================================================ 
#> [RESULT]   Mean estimate:            -1.057375 
#> [RESULT]   Standard error:           0.022033 
#> [RESULT]   95% CI:                   [-1.100560, -1.014191] 
#> [RESULT] ============================================================ 
summary(res)
#> NMAR Model Summary (Exponential tilting)
#> =================================
#> Y mean: -1.057375 (0.022033)
#> 95% CI: (-1.100559, -1.014192)
#> Converged: TRUE 
#> Variance method: bootstrap 
#> Total units: 500 
#> Respondents: 378 
#> Call: nmar(Y ~ x1, data = <data.frame: N=500>, engine = exponential_tilting)
#> 
#> Response-model (theta) coefficients:
#>   (Intercept)          : 0.876867
#>   Y                    : -0.261894
# }
```
