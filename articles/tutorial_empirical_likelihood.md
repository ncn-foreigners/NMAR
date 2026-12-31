# Empirical Likelihood

## Overview

This vignette demonstrates the empirical likelihood estimator for Not
Missing at Random data in the `NMAR` package. The primary estimand is
the full-data mean of the outcome Y under the QLS NMAR model. The method
implements the estimator of Qin, Leung, and Shao (2002), using empirical
likelihood weights that satisfy estimating equations for the response
mechanism and auxiliary moment constraints. For full derivations, see
the companion article “Empirical Likelihood Theory for NMAR”.

Key features:

- Supports `data.frame` (IID) and `survey.design` objects via the same
  [`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
  API.
- Analytic standard errors, or a bootstrap (IID resampling or survey
  replicate weights).
- Weight trimming.
- Rich S3 surface: [`summary()`](https://rdrr.io/r/base/summary.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html), `tidy()`,
  `glance()`, [`weights()`](https://rdrr.io/r/stats/weights.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html).

### Quick start

- Specify the model with a two-sided formula:
  `Y_miss ~ auxiliaries | response_predictors`.
  - The response model always includes an intercept and the evaluated
    LHS outcome expression Y for respondents.
  - Variables left of `|` enter the auxiliary constraints, variables
    right of `|` the response model.
  - Variables on the outcome RHS (e.g., `X1 + X2`) are auxiliaries.
    Supply their known population means via
    `auxiliary_means = c(X1 = ..., X2 = ...)`.
    - Alternatively, set `auxiliary_means = NULL` to estimate auxiliary
      means from the full input (unweighted for IID data.
      Design-weighted for surveys), corresponding to the QLS case that
      uses \bar X when X is observed for all sampled units.
  - A covariate that affects response should stand on both sides if it
    is known for nonrespondents or has a known mean, for example:
    `Y_miss ~ X1 + X2 | X1`.
  - The model is identified only with enough auxiliaries: at least as
    many as there are response predictors, counting the outcome.
    `Y_miss ~ X1 | X1` has one auxiliary for two predictors (`Y_miss`
    and `X1`), so there is no unique estimate. The method returns `NA`
    with a warning.
- Choose the method: `method = "el"`, or with options `method_el(...)`,
  e.g., `method_el(auxiliary_means = c(X1 = 0))`.
- Fit:
  `nmar(formula = Y_miss ~ X1 + X2 | X1, data = df_or_design, method = method_el(...))`.
- Inspect: [`summary()`](https://rdrr.io/r/base/summary.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`weights()`](https://rdrr.io/r/stats/weights.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html), and
  `fit$diagnostics`.

## Data-frame example

We simulate an NMAR mechanism where the response probability depends on
the unobserved outcome.

``` r

set.seed(123)
library(NMAR)

N <- 500
X <- rnorm(N)
eps <- rnorm(N)
Y <- 2 + 0.5 * X + eps

# NMAR response: depends on Y
p <- plogis(-1.0 + 0.4 * scale(Y)[, 1])
R <- runif(N) < p

dat <- data.frame(Y_miss = Y, X = X)
dat$Y_miss[!R] <- NA_real_
```

``` r

el_options <- method_el(auxiliary_means = c(X = 0))
# Fit EL estimator
fit <- nmar(
  formula = Y_miss ~ X,
  data = dat,
  method = el_options
)

summary(fit)
#> NMAR Result
#> ------------
#> Estimator: empirical likelihood
#> Response model: logit, Y_miss
#> Instruments: X
#> Respondents: 150 of 500
#> Mean of respondents: 2.214986
#> Mean of Y_miss: 1.878660 (se 0.226356, 95% CI: 1.435010, 2.322310)
#> 
#> Response model:
#>              Estimate Std. Error   z value Pr(>|z|)
#> (Intercept) -1.570694   0.506282 -3.102409 0.001920
#> Y_miss       0.366754   0.279543  1.311980 0.189527
```

Probit family:

``` r

el_options <- method_el(auxiliary_means = c(X = 0), family = "probit")

fit_probit <- nmar(
  formula = Y_miss ~ X,
  method = el_options,
  data = dat
)
summary(fit_probit)
#> NMAR Result
#> ------------
#> Estimator: empirical likelihood
#> Response model: probit, Y_miss
#> Instruments: X
#> Respondents: 150 of 500
#> Mean of respondents: 2.214986
#> Mean of Y_miss: 1.880128 (se 0.222675, 95% CI: 1.443693, 2.316563)
#> 
#> Response model:
#>              Estimate Std. Error   z value Pr(>|z|)
#> (Intercept) -0.949678   0.283112 -3.354426 0.000795
#> Y_miss       0.217504   0.159497  1.363686 0.172666
```

Tidy/glance summaries (via the `generics` package):

``` r

generics::tidy(fit)
#>          term   estimate std.error conf.low conf.high component statistic
#> 1      Y_miss  1.8786601 0.2263563  1.43501   2.32231  estimand        NA
#> 2 (Intercept) -1.5706942 0.5062822       NA        NA  response -3.102409
#> 3      Y_miss  0.3667545 0.2795428       NA        NA  response  1.311980
#>       p.value
#> 1          NA
#> 2 0.001919528
#> 3 0.189527040
generics::glance(fit)
#>     y_hat std.error conf.low conf.high converged trimmed_fraction
#> 1 1.87866 0.2263563  1.43501   2.32231      TRUE                0
#>   variance_method max_equation_residual nobs nobs_resp is_survey
#> 1   linearization           1.94326e-11  500       150     FALSE
```

Outputs and diagnostics at a glance (probability-scale weights sum to 1.
Population-scale weights sum to the analysis total N\_\text{pop}):

``` r

head(weights(fit), 10)
#>  [1] 0.008384402 0.008937803 0.004381958 0.014450653 0.006959120 0.007160884
#>  [7] 0.005995129 0.006358571 0.007390444 0.007842733
head(weights(fit, scale = "population"), 10)
#>  [1] 4.192201 4.468901 2.190979 7.225327 3.479560 3.580442 2.997564 3.179285
#>  [9] 3.695222 3.921366
head(fitted(fit), 10)
#>  [1] 0.2385382 0.2237686 0.4564170 0.1384020 0.2873926 0.2792951 0.3336042
#>  [8] 0.3145361 0.2706197 0.2550132
fit$diagnostics[c(
  "max_equation_residual",
  "constraint_sum_aux",
  "trimmed_fraction",
  "weight_max_share",
  "weight_ess"
)]
#> $max_equation_residual
#> [1] 1.94326e-11
#> 
#> $constraint_sum_aux
#>            X 
#> 5.059386e-12 
#> 
#> $trimmed_fraction
#> [1] 0
#> 
#> $weight_max_share
#> [1] 0.01445065
#> 
#> $weight_ess
#> [1] 137.3354
```

The standard errors above are analytic. `variance_method = "bootstrap"`
uses a bootstrap, which takes longer. It runs sequentially by default.
If the optional future.apply package is installed, it can use the user’s
future plan for parallel execution. You can control this via
`options(nmar.bootstrap_apply = "auto"|"base"|"future")`.

``` r

set.seed(123)
el_options <- method_el(
  auxiliary_means = c(X = 0),
  variance_method = "bootstrap",
  bootstrap_reps = 10
)
fit_boot <- nmar(
  formula = Y_miss ~ X,
  method = el_options,
  data = dat
)
se(fit_boot)
#> [1] 0.2761284
confint(fit_boot)
#>           2.5 %   97.5 %
#> Y_miss 1.337458 2.419862
```

## Respondents-only data

If you pass respondents-only data (the outcome contains no NA), provide
the total sample size via `n_total` in the options so the estimator can
recover the population response rate:

``` r

set.seed(124)
N <- 300
X <- rnorm(N)
eps <- rnorm(N)
Y <- 1.5 + 0.4 * X + eps
p <- plogis(-0.5 + 0.4 * scale(Y)[, 1])
R <- runif(N) < p
df_resp <- subset(data.frame(Y_miss = Y, X = X), R == 1)
eng_resp <- method_el(auxiliary_means = c(X = 0), n_total = N)
fit_resp <- nmar(Y_miss ~ X, data = df_resp, method = eng_resp)
summary(fit_resp)
#> NMAR Result
#> ------------
#> Estimator: empirical likelihood
#> Response model: logit, Y_miss
#> Instruments: X
#> Respondents: 102 of 300
#> Mean of respondents: 1.603744
#> Mean of Y_miss: 1.509469 (se 0.212923, 95% CI: 1.092148, 1.926790)
#> 
#> Response model:
#>              Estimate Std. Error   z value Pr(>|z|)
#> (Intercept) -0.886331   0.554162 -1.599407 0.109730
#> Y_miss       0.145580   0.367191  0.396469 0.691759
```

## Response covariates

Response can also depend on covariates. If a covariate is known for
nonrespondents, or its population mean is known, put it in both blocks.
The data then determine its coefficient well.

``` r

set.seed(125)
N <- 400
X1 <- rnorm(N)
X2 <- rnorm(N)
Z <- rnorm(N)
Y <- 1 + 0.6 * X1 + 0.6 * X2 + 0.3 * Z + rnorm(N)
p <- plogis(-0.6 + 0.5 * scale(Y)[, 1] + 0.4 * Z)
R <- runif(N) < p
df2 <- data.frame(Y_miss = Y, X1 = X1, X2 = X2, Z = Z)
df2$Y_miss[!R] <- NA_real_

# X1 and X2 are instruments, Z is a response covariate
fit_cov <- nmar(Y_miss ~ X1 + X2 + Z | Z, data = df2, method = method_el())
summary(fit_cov)
#> NMAR Result
#> ------------
#> Estimator: empirical likelihood
#> Response model: logit, Y_miss + Z
#> Instruments: X1, X2
#> Respondents: 151 of 400
#> Mean of respondents: 1.373952
#> Mean of Y_miss: 0.989570 (se 0.107447, 95% CI: 0.778977, 1.200162)
#> 
#> Response model:
#>              Estimate Std. Error   z value Pr(>|z|)
#> (Intercept) -0.871232   0.161188 -5.405083 0.000000
#> Y_miss       0.322821   0.123051  2.623482 0.008704
#> Z            0.531478   0.135610  3.919180 0.000089
#> 
#> Test of the extra totals: J = 1.541, df = 1, p = 0.214
```

A covariate that is known only for respondents can stand only right of
`|`. Its coefficient is then identified through the other auxiliaries
alone, often poorly:

``` r

fit_resp_only <- nmar(Y_miss ~ X1 + X2 | Z, data = df2, method = method_el())
c(both_blocks = se(fit_cov), response_only = se(fit_resp_only))
#>   both_blocks response_only 
#>     0.1074472     0.3039034
```

Auxiliary means and formulas:

- Names of `auxiliary_means` must match the `model.matrix` columns
  generated by the outcome RHS (for numeric variables this typically
  equals the variable names. For factors it corresponds to the indicator
  columns).
- Response-only predictors (to the right of `|`) do not need auxiliary
  means.

## Survey design example

The estimator supports complex surveys via
[`survey::svydesign()`](https://rdrr.io/pkg/survey/man/svydesign.html).
This chunk runs only if the `survey` package is available. If the survey
weights were normalized (for example, rescaled to sum to the sample
size), pass an appropriate population total via
`method_el(n_total = ...)` so that population-scale EL weights are on
the intended scale.

``` r

suppressPackageStartupMessages(library(survey))
data(api, package = "survey")

set.seed(42)
apiclus1$api00_miss <- apiclus1$api00
ystd <- scale(apiclus1$api00)[, 1]
prob <- plogis(-0.5 + 0.4 * ystd + 0.2 * scale(apiclus1$ell)[, 1])
miss <- runif(nrow(apiclus1)) > prob
apiclus1$api00_miss[miss] <- NA_real_

dclus1 <- svydesign(id = ~dnum, weights = ~pw, data = apiclus1, fpc = ~fpc)
# The method can infer design-weighted auxiliary means from the full design, 
# or you can supply known population means via auxiliary_means.
el_options <- method_el(auxiliary_means = NULL)

fit_svy <- nmar(
  formula = api00_miss ~ ell + meals | ell,
  data = dclus1,
  method = el_options
)
summary(fit_svy)
#> NMAR Result
#> ------------
#> Estimator: empirical likelihood
#> Response model: logit, api00_miss + ell
#> Instruments: meals
#> Respondents: 65 of 183
#> Population size: 6194.000324 (sum of weights)
#> Mean of respondents: 657.169231
#> Mean of api00_miss: 632.168654 (se 21.957553, 95% CI: 585.074386, 679.262922)
#> 
#> Response model:
#>              Estimate Std. Error   t value Pr(>|t|)
#> (Intercept) -6.673386   1.388123 -4.807489 0.000279
#> api00_miss   0.007602   0.001884  4.034244 0.001231
#> ell          0.043242   0.009417  4.591823 0.000419
```

## Practical guidance

- Identification: without enough auxiliaries, or if no response model
  reproduces the totals, the estimate is `NA` with a warning that says
  why.
- Units: the variables are scaled internally, so results do not depend
  on the units. The argument `standardize` has no effect any more.
- Several solutions: a warning says that there is more than one. Compare
  them in `fit$diagnostics$roots`. Skewed outcomes are often affected; a
  transformation such as `log(Y_miss)` changes the response model and
  the estimated mean, so use it only if it makes sense for the problem.
- Extreme weights: see `weight_max_share` and `weight_ess` in
  `fit$diagnostics`. A finite `trim_cap` limits the weights. It needs
  `variance_method = "bootstrap"` for a standard error.
- Auxiliary means far from the values of respondents give a warning.
  Check their units and source.
- Solver: `control = list(maxit = 200, tol = 1e-12)` allows more
  iterations or a smaller tolerance. The parameters of the solver used
  until version 0.3.0 (`xtol`, `ftol`, `global`, …) are ignored with a
  warning.

## References and further reading

- Qin, J., Leung, D., and Shao, J. (2002). Estimation with survey data
  under nonignorable nonresponse or informative sampling. Journal of the
  American Statistical Association, 97(457), 193-200.
  <doi:10.1198/016214502753479338>
- Chen, J. and Sitter, R. R. (1999). A pseudo empirical likelihood
  approach to the effective use of auxiliary information in complex
  surveys. Statistica Sinica, 9, 385-406.
- Wu, C. (2005). Algorithms and R codes for the pseudo empirical
  likelihood method in survey sampling. Survey Methodology, 31(2),
  239-243.
- For implementation details, see the companion article “Empirical
  Likelihood Theory for NMAR”.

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
#> [1] survey_4.5      survival_3.8-12 Matrix_1.7-6    NMAR_0.7.0     
#> 
#> loaded via a namespace (and not attached):
#>  [1] jsonlite_2.1.0    compiler_4.6.2    Rcpp_1.1.2        parallel_4.6.2   
#>  [5] jquerylib_0.1.4   globals_0.21.0    splines_4.6.2     systemfonts_1.3.6
#>  [9] textshaping_1.1.0 yaml_2.3.12       fastmap_1.2.0     lattice_0.23-1   
#> [13] R6_2.6.1          generics_0.1.4    Formula_1.2-6     knitr_1.53       
#> [17] future_1.83.0     desc_1.4.3        DBI_1.4.0         bslib_0.12.0     
#> [21] rlang_1.3.0       cachem_1.1.0      xfun_0.64         fs_2.1.0         
#> [25] sass_0.5.0        otel_0.3.0        cli_3.6.6         pkgdown_2.2.1    
#> [29] progressr_1.2.0   digest_0.6.39     lifecycle_1.0.5   evaluate_1.0.5   
#> [33] listenv_1.2.0     codetools_0.2-20  ragg_1.6.0        mitools_2.7      
#> [37] parallelly_1.50.0 rmarkdown_2.33    tools_4.6.2       htmltools_0.5.9
```
