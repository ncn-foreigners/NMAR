# Induced Logistic Regression

## Overview

This vignette demonstrates the induced logistic regression estimator for
Not Missing at Random outcomes implemented in the `NMAR` package.

The primary estimand is the full-data mean of the outcome $`Y`$:

``` math
\tau = E(Y).
```

The method targets $`\tau`$ under a model in which the response
probability can depend on the possibly missing outcome, for example
through a logistic model of the form
$`\Pr(R=1\mid X,Y) = 1 / (1 + \exp\{\alpha_0 + x_1^T\beta + \gamma Y\})`$.

Induced-logit follows the 2-step construction of Li, Qin, and Liu
(2023):

1.  Fit an outcome regression on respondents to estimate
    $`\mu(x;\xi) = E(Y \mid X=x, R=1)`$.
2.  Fit an induced logistic regression for the response indicator $`R`$
    on $`x_1`$ and $`\hat\mu(x)`$.

The output is a plug-in estimate of $`\tau`$ based on $`\hat\mu(x)`$,
the fitted response rate, and a stabilized exponential-tilt moment ratio
computed from respondent residuals.

Assumptions and scope:

- Only the outcome may be missing. Covariates used in either model must
  be fully observed for all sampled units.
- The method is not doubly robust: misspecifying either the mu
  regression or the response model can bias $`\hat\tau`$.
- Identification can be weak when $`\hat\mu(x)`$ is (nearly) collinear
  with the $`x_1`$ predictors.

The package also supports `survey::survey.design` objects via a
weight-based pseudo-likelihood extension. This survey extension is not
derived in the Li-Qin-Liu IID theory. It should be viewed as a pragmatic
generalization that uses analysis weights in the estimating equations.
See the induced-logit theory article on the package website for details
and limitations.

Key features:

- Supports `data.frame` (IID) and `survey.design` objects via the same
  [`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
  API.
- Variance via bootstrap (IID resampling or survey replicate weights).
- Optional standardization (`standardize = TRUE`) as a
  reparameterization for numerical stability.
- Rich S3 surface: [`summary()`](https://rdrr.io/r/base/summary.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html), `tidy()`,
  `glance()`, [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html).

``` r

library(NMAR)
```

### Quick start

- Represent nonresponse by setting the outcome to `NA` for
  nonrespondents.
- Specify a two-block formula: `y_miss ~ mu_covariates | x1_covariates`
  - Left of `|`: covariates used for the respondent mu regression (Step
    1).
  - Right of `|`: covariates used in the induced response model (Step
    2). If omitted, the missingness block defaults to `| 1`.
- Choose the engine: `induced_logit_engine(...)`.
- Fit with `nmar(...)` and inspect with
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html), and
  `fit$diagnostics`.

Minimal example:

``` r

eng <- induced_logit_engine(variance_method = "none", standardize = TRUE)
fit <- nmar(y_miss ~ x1 + x2 | x1, data = df, engine = eng)
summary(fit)
```

## Data frame example (IID)

We simulate an NMAR mechanism where response depends on the (possibly
missing) outcome. This violates MAR, and induced-logit targets the
full-data mean $`E(Y)`$ under its modeling assumptions.

``` r

set.seed(123)
n <- 400

x1 <- rnorm(n)
x2 <- rnorm(n)

# True outcome model
y <- 1.5 + 0.7 * x1 - 0.2 * x2 + rnorm(n)

# NMAR response: depends on y and x1
p <- plogis(-0.7 + 0.25 * scale(y)[, 1] + 0.15 * x1)
r <- rbinom(n, 1, p)
if (all(r == 1L)) r[1] <- 0L
if (all(r == 0L)) r[1] <- 1L

df <- data.frame(
  y_miss = ifelse(r == 1L, y, NA_real_),
  x1 = x1,
  x2 = x2
)
```

Fit induced-logit:

``` r

eng <- induced_logit_engine(
  variance_method = "none",
  standardize = TRUE,
  on_failure = "error"
)

fit <- nmar(
  formula = y_miss ~ x1 + x2 | x1,
  data = df,
  engine = eng
)

summary(fit)
#> NMAR Model Summary
#> =================
#> y_miss mean: 0.422436
#> Converged: TRUE 
#> Variance method: none 
#> Variance notes: Variance skipped (variance_method='none') 
#> Total units: 400 
#> Respondents: 135 
#> Call: nmar(y_miss ~ x1 + x2 | x1, data = <data.frame: N=400>, engine = induced_logistic)
#> 
#> Induced-logit diagnostics:
#>   eta_hat: 0.337500 
#>   mu_bar: 1.681911 
#>   M2/M1: -1.901095 
#>   gamma (paper): -2.418029 
#>   alpha0 (paper; derived): 2.250096 
#> 
#> Missingness-model coefficients (GLM, logit Pr(R=1|x)):
#>   Note: paper parameters have the opposite sign; gamma_paper = -coef(mu_hat).
#>              Estimate Std. Error   z value Pr(>|z|)
#> (Intercept) -4.750011   3.711539 -1.279796 0.200617
#> x1          -1.059791   1.385446 -0.764946 0.444304
#> mu_hat       2.418029   2.211617  1.093331 0.274249
#> 
#> Gamma (paper; = -coef(mu_hat)): -2.418029
```

For this simulated dataset, we can compare:

- The true mean `mean(y)` (known because we simulated full data).
- The naive mean `mean(y_miss, na.rm = TRUE)` based only on respondents.
- The induced-logit estimate `fit$y_hat`.

``` r

c(
  y_true_mean = mean(y),
  naive_respondent_mean = mean(df$y_miss, na.rm = TRUE),
  induced_logit_hat = as.numeric(fit$y_hat)
)
#>           y_true_mean naive_respondent_mean     induced_logit_hat 
#>             1.5545442             1.8299692             0.4224357
```

### What to look at in the result

The induced-logit result exposes:

- `fit$y_hat`: the estimate of $`\tau = E(Y)`$.
- `coef(fit)`: the Step 2 GLM coefficients for `logit{Pr(R=1|x)}` on the
  GLM scale.
- `fitted(fit)`: fitted response probabilities.
- `fit$diagnostics`: useful quantities such as `eta_hat` (response
  rate), `gamma_hat_paper` (paper-scale coefficient on `mu_hat`, equal
  to the negation of the fitted GLM coefficient on `mu_hat`), and a
  conditioning diagnostic for the Step 2 design matrix.

Note: `coef(fit)` returns coefficients on the GLM scale. The paper
parameter `gamma_hat_paper` is a derived quantity defined as
`-coef(mu_hat)`.

Note: in `coef(fit)`, the coefficient corresponding to `mu_hat` may
appear under the internal reserved name `..nmar_mu_hat..`.
`summary(fit)` prints it as `mu_hat`.

``` r

fit$diagnostics[c(
  "eta_hat",
  "mu_bar",
  "m2_over_m1",
  "gamma_hat_paper",
  "alpha0_hat_paper",
  "response_model_condition_number"
)]
#> $eta_hat
#> [1] 0.3375
#> 
#> $mu_bar
#> [1] 1.681911
#> 
#> $m2_over_m1
#> [1] -1.901095
#> 
#> $gamma_hat_paper
#> [1] -2.418029
#> 
#> $alpha0_hat_paper
#> [1] 2.250096
#> 
#> $response_model_condition_number
#> [1] 84.7902

head(coef(fit), 10)
#>     (Intercept)              x1 ..nmar_mu_hat.. 
#>       -4.750011       -1.059791        2.418029
head(fitted(fit), 10)
#>  [1] 0.2877546 0.3656573 0.5062748 0.3377845 0.3107616 0.5737427 0.3878869
#>  [8] 0.2058315 0.2977998 0.2839461
```

Tidy and glance summaries:

``` r

generics::tidy(fit)
#>              term   estimate std.error conf.low conf.high component  statistic
#> 1          y_miss  0.4224357        NA       NA        NA  estimand         NA
#> 2     (Intercept) -4.7500107  3.711539       NA        NA  response -1.2797956
#> 3              x1 -1.0597912  1.385446       NA        NA  response -0.7649458
#> 4 ..nmar_mu_hat..  2.4180289  2.211617       NA        NA  response  1.0933309
#>     p.value
#> 1        NA
#> 2 0.2006170
#> 3 0.4443038
#> 4 0.2742485
generics::glance(fit)
#>       y_hat std.error conf.low conf.high converged trimmed_fraction
#> 1 0.4224357        NA       NA        NA      TRUE               NA
#>   variance_method jacobian_condition_number max_equation_residual
#> 1            none                        NA                    NA
#>   min_denominator fraction_small_denominators nobs nobs_resp is_survey
#> 1              NA                          NA  400       135     FALSE
```

## Understanding the formula blocks

The induced-logit engine uses the two RHS blocks:

- Left block (mu): `y_miss ~ mu_covariates | ...` fits $`\hat\mu(x)`$ on
  respondents only.
- Right block (x1): `... | x1_covariates` fits the induced response
  model for $`R`$ using predictors $`x_1`$ and $`\hat\mu(x)`$.

Practical guidance for choosing blocks:

- Put covariates that help predict $`Y`$ among respondents into the mu
  block.
- Put covariates you believe directly affect response into the x1 block.
- Identification and stability: Step 2 regresses $`R`$ on both $`x_1`$
  and $`\hat\mu(x)`$. If $`\hat\mu(x)`$ is (nearly) a linear combination
  of the $`x_1`$ design matrix columns, the induced-logit fit can be
  weakly identified or fail. Inspect
  `fit$diagnostics$response_model_condition_number` and be cautious when
  it is very large.
- A common pattern is to include a “shadow variable” (predicts $`Y`$ but
  does not enter the response model) in the mu block but not in the x1
  block.

If you omit the `|` block, the response model uses only an intercept and
$`\hat\mu(x)`$:

``` r

fit_int_only <- nmar(
  formula = y_miss ~ x1 + x2,
  data = df,
  engine = eng
)
summary(fit_int_only)
#> NMAR Model Summary
#> =================
#> y_miss mean: 1.277016
#> Converged: TRUE 
#> Variance method: none 
#> Variance notes: Variance skipped (variance_method='none') 
#> Total units: 400 
#> Respondents: 135 
#> Call: nmar(y_miss ~ x1 + x2, data = <data.frame: N=400>, engine = induced_logistic)
#> 
#> Induced-logit diagnostics:
#>   eta_hat: 0.337500 
#>   mu_bar: 1.681911 
#>   M2/M1: -0.611162 
#>   gamma (paper): -0.671868 
#>   alpha0 (paper; derived): 1.620717 
#> 
#> Missingness-model coefficients (GLM, logit Pr(R=1|x)):
#>   Note: paper parameters have the opposite sign; gamma_paper = -coef(mu_hat).
#>              Estimate Std. Error   z value Pr(>|z|)
#> (Intercept) -1.827776   0.377764 -4.838411 0.000001
#> mu_hat       0.671868   0.204989  3.277576 0.001047
#> 
#> Gamma (paper; = -coef(mu_hat)): -0.671868
```

No-intercept mu models are allowed. When `standardize = TRUE`, the
engine scales but does not center mu predictors if the mu model omits
the intercept so that fitted values are invariant:

``` r

fit_no_int <- nmar(
  formula = y_miss ~ x1 + x2 - 1 | x1,
  data = df,
  engine = eng
)
summary(fit_no_int)
#> NMAR Model Summary
#> =================
#> y_miss mean: 0.351985
#> Converged: TRUE 
#> Variance method: none 
#> Variance notes: Variance skipped (variance_method='none') 
#> Total units: 400 
#> Respondents: 135 
#> Call: nmar(y_miss ~ x1 + x2 - 1 | x1, data = <data.frame: N=400>, engine = induced_logistic)
#> 
#> Induced-logit diagnostics:
#>   eta_hat: 0.337500 
#>   mu_bar: 0.015858 
#>   M2/M1: 0.507361 
#>   gamma (paper): -0.964873 
#>   alpha0 (paper; derived): 1.695387 
#> 
#> Missingness-model coefficients (GLM, logit Pr(R=1|x)):
#>   Note: paper parameters have the opposite sign; gamma_paper = -coef(mu_hat).
#>              Estimate Std. Error   z value Pr(>|z|)
#> (Intercept) -0.706294   0.109020 -6.478582 0.000000
#> x1          -0.589371   0.480117 -1.227558 0.219613
#> mu_hat       0.964873   0.438169  2.202054 0.027661
#> 
#> Gamma (paper; = -coef(mu_hat)): -0.964873
```

## Bootstrap variance

Use `variance_method = "bootstrap"` to compute a bootstrap standard
error. For speed in vignettes, we use a small number of replicates.

For real analyses, consider using more replicates (for example 200 to
500) and expect higher runtime. Bootstrap failures can occur when the
response rate is very low or when the Step 2 induced logistic regression
is unstable in some resamples.

``` r

set.seed(123)
eng_boot <- induced_logit_engine(
  variance_method = "bootstrap",
  bootstrap_reps = 10,
  standardize = TRUE,
  on_failure = "error"
)
fit_boot <- nmar(
  formula = y_miss ~ x1 + x2 | x1,
  data = df,
  engine = eng_boot
)
se(fit_boot)
#> [1] 0.3528417
confint(fit_boot)
#>             2.5 %   97.5 %
#> y_miss -0.2691213 1.113993
fit_boot$inference$message
#> [1] "Calculation successful"
```

Bootstrap evaluation runs sequentially by default. If the optional
`future.apply` package is installed, bootstrap may run in parallel under
the user’s
[`future::plan()`](https://future.futureverse.org/reference/plan.html).
You can control this via:

``` r

options(nmar.bootstrap_apply = "auto") # default
options(nmar.bootstrap_apply = "base") # always sequential
options(nmar.bootstrap_apply = "future") # requires future.apply
```

## Survey design example

The engine supports `survey::survey.design` objects via a weight-based
pseudo-likelihood extension. This survey path is not derived in the
Li-Qin-Liu IID theory; it should be viewed as a pragmatic generalization
that treats analysis weights as multiplicities in the estimating
equations.

``` r

suppressPackageStartupMessages(library(survey))

set.seed(456)
w <- runif(nrow(df), 0.5, 2)
des <- svydesign(ids = ~1, weights = ~w, data = df)

eng_svy <- induced_logit_engine(
  variance_method = "none",
  standardize = TRUE,
  on_failure = "error",
  survey_design_policy = "strict"
)

fit_svy <- nmar(
  formula = y_miss ~ x1 + x2 | x1,
  data = des,
  engine = eng_svy
)
summary(fit_svy)
#> NMAR Model Summary
#> =================
#> y_miss mean: 0.634193
#> Converged: TRUE 
#> Variance method: none 
#> Variance notes: Variance skipped (variance_method='none') 
#> Total units: 503.2098 
#> Respondents: 135 
#> Call: nmar(y_miss ~ x1 + x2 | x1, data = <survey.design: N=503.210>, engine = induced_logistic)
#> 
#> Induced-logit diagnostics:
#>   eta_hat: 0.329391 
#>   mu_bar: 1.761477 
#>   M2/M1: -1.680984 
#>   gamma (paper): -2.096109 
#>   alpha0 (paper; derived): 2.524802 
#> 
#> Missingness-model coefficients (GLM, logit Pr(R=1|x)):
#>   Note: paper parameters have the opposite sign; gamma_paper = -coef(mu_hat).
#>              Estimate Std. Error   t value Pr(>|t|)
#> (Intercept) -4.415948   3.188130 -1.385122 0.166789
#> x1          -0.699608   1.058135 -0.661171 0.508884
#> mu_hat       2.096109   1.820091  1.151650 0.250154
#> 
#> Gamma (paper; = -coef(mu_hat)): -2.096109
```

### survey_design_policy: strict vs warn (FPC toy example)

Some survey design features can require handling beyond analysis weights
(for example FPC, PPS, or multistage probabilities). Induced-logit
currently treats these as out of scope for the weight-only extension,
and uses `survey_design_policy` to control behavior:

- `survey_design_policy = "strict"` (default): fail fast with an
  informative error.
- `survey_design_policy = "warn"`: proceed with a warning.

This example uses an FPC field to trigger the policy.

``` r

df_fpc <- df
df_fpc$fpc <- rep(nrow(df_fpc) + 100L, nrow(df_fpc))
des_fpc <- survey::svydesign(ids = ~1, weights = ~w, fpc = ~fpc, data = df_fpc)

eng_strict <- induced_logit_engine(
  variance_method = "none",
  standardize = TRUE,
  on_failure = "error",
  survey_design_policy = "strict"
)

strict_try <- try(
  nmar(y_miss ~ x1 + x2 | x1, data = des_fpc, engine = eng_strict),
  silent = TRUE
)
inherits(strict_try, "try-error")
#> [1] TRUE

eng_warn <- induced_logit_engine(
  variance_method = "none",
  standardize = TRUE,
  on_failure = "error",
  survey_design_policy = "warn"
)

fit_warn <- nmar(y_miss ~ x1 + x2 | x1, data = des_fpc, engine = eng_warn)
#> Warning: induced-logit survey path: induced-logit survey implementation assumes weight-based estimating equations.
#>   Detected design features: FPC.
#>   These features can require additional probability/FPC handling beyond analysis weights.
fit_warn$diagnostics$survey_design_policy
#> [1] "warn"
```

Survey bootstrap variance uses bootstrap replicate weights and requires
the suggested package `svrep`:

``` r

set.seed(456)
eng_svy_boot <- induced_logit_engine(
  variance_method = "bootstrap",
  bootstrap_reps = 10,
  standardize = TRUE,
  on_failure = "error",
  survey_design_policy = "strict"
)
fit_svy_boot <- nmar(
  formula = y_miss ~ x1 + x2 | x1,
  data = des,
  engine = eng_svy_boot
)
se(fit_svy_boot)
#> [1] 0.3521416
```

## Practical guidance

### Model specification tips

- Separate roles: use the mu block for predicting $`Y`$ among
  respondents, and the x1 block for variables you believe directly
  affect response.
- Avoid redundancy: do not put the exact same information in both blocks
  if it makes $`\hat\mu(x)`$ nearly a linear combination of the x1
  design matrix.
- Consider a shadow variable: include a predictor of $`Y`$ in the mu
  block that is excluded from the x1 block.

### Checklist after fitting

Inspect these diagnostics to assess stability and plausibility:

- `eta_hat`: observed response rate.
- `gamma_hat_paper`: paper-scale coefficient on $`\hat\mu(x)`$ in
  Step 2. Extremely large magnitude can indicate separation or weak
  identification.
- `response_model_condition_number`: conditioning of the Step 2 design
  matrix. Very large values indicate weak identification.
- `m2_over_m1` and `log_m1_hat`: exponential-tilt moment summaries,
  extreme values can indicate an unstable tilt implied by
  $`\hat\gamma`$.
- `alpha0_hat_paper`: derived intercept on the paper scale (see the
  theory vignette).
- `warnings`: captured warnings from Step 1 and Step 2 fits.

``` r

fit$diagnostics[c(
  "eta_hat",
  "gamma_hat_paper",
  "response_model_condition_number",
  "m2_over_m1",
  "log_m1_hat",
  "alpha0_hat_paper"
)]
#> $eta_hat
#> [1] 0.3375
#> 
#> $gamma_hat_paper
#> [1] -2.418029
#> 
#> $response_model_condition_number
#> [1] 84.7902
#> 
#> $m2_over_m1
#> [1] -1.901095
#> 
#> $log_m1_hat
#> [1] 2.499915
#> 
#> $alpha0_hat_paper
#> [1] 2.250096
fit$diagnostics$warnings
#> $mu
#> character(0)
#> 
#> $induced_glm
#> character(0)
```

### Common tuning choices

- Identification: Step 2 fits a logistic regression of $`R`$ on $`x_1`$
  and $`\hat\mu(x)`$. If $`\hat\mu(x)`$ is (nearly) collinear with the
  $`x_1`$ design matrix, the induced-logit parameters can be weakly
  identified or not identifiable. Inspect
  `fit$diagnostics$response_model_condition_number`.
- Standardization: `standardize = TRUE` often improves numerical
  stability.
- Step 2 control: You can pass GLM control parameters via
  `control = list(maxit = ..., epsilon = ...)`.

``` r

eng_ctrl <- induced_logit_engine(
  variance_method = "none",
  standardize = TRUE,
  control = list(maxit = 100),
  on_failure = "error"
)
fit_ctrl <- nmar(y_miss ~ x1 + x2 | x1, data = df, engine = eng_ctrl)
```

- Survey designs: The survey path is a pseudo-likelihood extension.
  Calibrated and post-stratified designs are rejected. Designs with
  PPS/FPC/multistage probability structure can require additional
  handling beyond analysis weights. Use
  `survey_design_policy = "strict"` (default) to fail fast or `"warn"`
  to proceed with a warning.

## Troubleshooting

Common error messages and typical causes:

- “Outcome-model (mu) covariates must be fully observed” or
  “Missingness-model (x1) covariates must be fully observed”: at least
  one predictor has NA values. Induced-logit requires fully observed
  covariates.
- “Outcome regression produced NA/Inf predictions on full data”: the mu
  fit is not usable for prediction on the full sample (often rank
  deficiency or factor levels that appear only among nonrespondents).
- “Induced-logit response model is not identifiable: design matrix is
  rank deficient”: Step 2 has exact multicollinearity (for example,
  duplicate predictors).
- “Induced-logit response model is nearly non-identifiable (extreme
  conditioning)”: Step 2 is extremely ill-conditioned (often
  $`\hat\mu(x)`$ nearly collinear with $`x_1`$). Consider simplifying
  blocks or using `standardize = TRUE`.
- “Induced-logit response model did not converge”: the Step 2 GLM did
  not converge. Increase iterations via `control = list(maxit = ...)`,
  or simplify predictors.
- “does not support calibrated/post-stratified designs”: the design
  contains calibration or post-stratification adjustments.
- “assumes weight-based estimating equations”: the design contains
  PPS/FPC or multistage probability features and
  `survey_design_policy = "strict"` was used.
- Bootstrap failures: low response rates or Step 2 instability can cause
  failed bootstrap replicates. Increase `bootstrap_reps`, use
  `standardize = TRUE`, and simplify model blocks.

## References and further reading

- Li, P., Qin, J., and Liu, Y. (2023). Instability of Inverse
  Probability Weighting Methods and a Remedy for Nonignorable Missing
  Data. Biometrics, 79(4), 3215-3226.
  <https://doi.org/10.1111/biom.13881>
- For implementation details, see the induced-logit theory article on
  the package website:
  <https://ncn-foreigners.ue.poznan.pl/NMAR/articles/induced_logit_theory.html>.

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] grid      stats     graphics  grDevices utils     datasets  methods  
#> [8] base     
#> 
#> other attached packages:
#> [1] survey_4.5      survival_3.8-12 Matrix_1.7-6    NMAR_0.2.0     
#> 
#> loaded via a namespace (and not attached):
#>  [1] jsonlite_2.1.0    compiler_4.6.2    Rcpp_1.1.2        nleqslv_3.4.0    
#>  [5] parallel_4.6.2    jquerylib_0.1.4   globals_0.21.0    splines_4.6.2    
#>  [9] systemfonts_1.3.6 textshaping_1.1.0 yaml_2.3.12       fastmap_1.2.0    
#> [13] lattice_0.23-1    R6_2.6.1          generics_0.1.4    Formula_1.2-6    
#> [17] knitr_1.53        MASS_7.3-66       future_1.83.0     desc_1.4.3       
#> [21] DBI_1.4.0         bslib_0.12.0      rlang_1.3.0       cachem_1.1.0     
#> [25] xfun_0.64         fs_2.1.0          sass_0.5.0        svrep_0.9.2      
#> [29] otel_0.3.0        cli_3.6.6         pkgdown_2.2.1     progressr_1.2.0  
#> [33] digest_0.6.39     lifecycle_1.0.5   evaluate_1.0.5    lpSolve_5.6.23   
#> [37] listenv_1.2.0     codetools_0.2-20  ragg_1.6.0        mitools_2.7      
#> [41] parallelly_1.50.0 rmarkdown_2.33    tools_4.6.2       htmltools_0.5.9  
#> [45] sampling_2.11
```
