# Exponential Tilting

``` r

library(NMAR)
```

## Overview

This vignette demonstrates the Parametric Exponential Tilting estimator
for handling Not Missing at Random (NMAR). This method implements the
maximum likelihood approach described in Riddles, Kim, and Im (2016)

## Input data

This method is applicable when: - Data is individual-level with both the
outcome variable and auxiliary covariates. - The outcome variable
follows a known distribution (e.g., normal).

### Required Structure

- **Outcome Variable**: A continuous variable subject to nonresponse
  (e.g., `y`).
- **Outcome covariates**: Variables related to the outcome (e.g., `x`).
- **Response covariates**: (optional) Variables that affect response
  directly, besides the outcome.
- **Instrument**: At least one outcome covariate that is not a response
  covariate. It is related to the outcome, but not to response given the
  outcome and the response covariates.

``` r

set.seed(1108)
head(riddles_case1)
#>            x          y     y_true delta
#> 1 0.45763402 -1.7736289 -1.7736289     1
#> 2 0.51906283         NA -0.4653327     0
#> 3 0.46298539         NA -0.5328213     0
#> 4 1.59425312         NA -0.7447774     0
#> 5 1.33728505  0.6900794  0.6900794     1
#> 6 0.07122291  0.7444041  0.7444041     1
```

``` r

y_original <- riddles_case1$y_true # to compare with true values
```

## Engine Configuration

The estimation is configured using `exptilt_engine`. Critical parameters
include the assumed outcome density for respondents and the variance
estimation method

The model is specified via a formula:
`Outcome ~ Outcome_Covariates | Response_Covariates`.

- **LHS**: The outcome variable (`Y`) containing missing values. It
  always enters the response model.
- **RHS, left of `|`**: Covariates of the outcome model. Those that are
  not repeated right of `|` are the instruments.
- **RHS, right of `|`**: Covariates of the response model. They also
  enter the outcome model. Without `|`, response depends on the outcome
  only.

``` r

# Exptilt engine configuration
exptilt_config <- exptilt_engine(
  y_dens = 'normal', # Assume f(y|x, delta=1) is Normal
  family = 'logit', # Logit link for response probability
  variance_method = 'bootstrap', # 50 replicates, see bootstrap_reps
  standardize = FALSE
)

formula = y ~x
res <- nmar(formula = formula, data = riddles_case1, engine = exptilt_config, trace_level = 0)
```

## Results

The function returns an object containing the estimated coefficients for
the response model and the adjusted mean estimate for the outcome.

The adjusted mean is calculated using propensity score weighting, where
the weights are derived from the fitted nonignorable response model

``` r

print(res)
#> NMAR Result (Exponential tilting)
#> -------------------------------
#> y mean: -1.003283 (0.070639)
#> Converged: TRUE 
#> Variance method: bootstrap 
#> Estimator: exponential_tilting 
#> Sample size: 500 (respondents: 368)
#> 
#> Exptilt diagnostics:
#>   Loss value: 0.000000 -0.000000 
#>   Iterations: 4 
#>   Variance method: bootstrap 
#>   Bootstrap reps: 50 
#>   Stopping threshold: 1e-06
```

``` r

coef(res)
#> (Intercept)           y 
#>   0.8631302  -0.1720469
```

Comparing the results to the true population mean (known from the
synthetic generation) demonstrates the bias correction.

``` r

y_true_mean <- mean(riddles_case1$y_true)
est_mean <- as.numeric(res$y_hat)
se <- res$se

cat('Estimated (NMAR) Mean:', sprintf('%.4f', est_mean),
    ' (SE:', sprintf('%.4f', se), ')\n')
#> Estimated (NMAR) Mean: -1.0033  (SE: 0.0706 )
cat('True Y Mean:          ', sprintf('%.4f', y_true_mean), '\n')
#> True Y Mean:           -1.0105
cat('Naive (MCAR) Mean:     ', sprintf('%.4f', mean(riddles_case1$y, na.rm = TRUE)), '\n')
#> Naive (MCAR) Mean:      -1.0716
```

## Response covariates

Here response depends on the outcome and on `x1`, and `x2` is the
instrument. The true mean is 1.

``` r

set.seed(1)
n <- 1500
x1 <- rnorm(n)
x2 <- rnorm(n)
y <- 1 + 0.5 * x1 + 0.8 * x2 + rnorm(n, sd = 0.8)
observed <- runif(n) < plogis(0.9 + 0.3 * x1 - 0.5 * y)
dat <- data.frame(y = ifelse(observed, y, NA), x1, x2)

fit <- nmar(y ~ x2 | x1, data = dat, engine = exptilt_engine(variance_method = "none"))
c(respondents = mean(dat$y, na.rm = TRUE), tilting = as.numeric(fit$y_hat))
#> respondents     tilting 
#>   0.7719791   0.9971366
```

## Survey designs

The engine supports survey.design objects. When provided, the algorithm
incorporates sampling weights into the likelihood estimation and the
final propensity score weighting.

The weights affect both the estimation of the respondent density f(y∣x)
and the solution to the mean score equation, ensuring population-level
inference

``` r

# if survey is installed
if (requireNamespace("survey", quietly = TRUE)) {

  library('survey')
  surv_test_weights <- runif(length(riddles_case1$y), 0.9, 1.1)
  surv_test_data <- svydesign(ids = ~1, data = riddles_case1, weights = ~surv_test_weights)

  exptilt_config <- exptilt_engine(
     standardize = FALSE,
     on_failure = "error",
     supress_warnings = FALSE,
     family = "logit",
     y_dens = "normal",
     variance_method = "bootstrap"
)


  formula = y ~ x
  res <- nmar(formula = formula, data = surv_test_data, engine = exptilt_config, trace_level = 3)
  print(res)

}
#> Loading required package: grid
#> Loading required package: Matrix
#> Loading required package: survival
#> 
#> Attaching package: 'survey'
#> The following object is masked from 'package:graphics':
#> 
#>     dotchart
#> [STEP-1] ============================================================ 
#> [STEP-1]   EXPTILT ESTIMATION STARTED 
#> [STEP-1] ============================================================ 
#> [INFO] Running with trace_level = 3 
#> [INFO] Formula: y ~ x 
#> [INFO]  
#> [INFO] -- DATA SUMMARY -- 
#> [INFO]   Total observations:      500 
#> [INFO]   Respondents:             368 (73.6%) 
#> [INFO]   Non-respondents:         132 (26.4%) 
#> [INFO]  
#> [INFO] -- MODEL SPECIFICATION -- 
#> [INFO]   Outcome variable:        y 
#> [INFO]   Auxiliary variables:     x 
#> [INFO]   Missingness predictors:  (intercept only) 
#> [INFO]   Response model:          logit 
#> [INFO]   Outcome density:         normal 
#> [INFO]   Standardization:         disabled 
#> [INFO]  
#> [INFO] -- PARAMETER INITIALIZATION -- 
#> [INFO]   Number of parameters:    2 
#> [DETAIL-3]  
#> [INFO]   Initial values: 
#> [INFO]     (Intercept)               =  0.0000  [response model intercept] 
#> [INFO]     y                         =  0.0000  [outcome effect on response] 
#> [INFO]  
#> [INFO] -- CONDITIONAL DENSITY ESTIMATION -- 
#> [INFO]   Selected distribution:   normal 
#> [INFO]   Density parameters:      3 
#> [INFO]   Fitted density model summary: 
#> [INFO]  
#> 
#> Call:
#> glm(formula = y ~ M - 1, family = gaussian(), weights = w)
#> 
#> Coefficients:
#>              Estimate Std. Error t value Pr(>|t|)    
#> M(Intercept) -1.06440    0.04864  -21.88   <2e-16 ***
#> Mx            1.11698    0.06711   16.64   <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> (Dispersion parameter for gaussian family taken to be 0.8704937)
#> 
#>     Null deviance: 981.97  on 368  degrees of freedom
#> Residual deviance: 318.60  on 366  degrees of freedom
#> AIC: 997.89
#> 
#> Number of Fisher Scoring iterations: 2
#> 
#> [INFO]   Computing density matrices... 
#> [INFO]   Outcomes in the sums:    368 
#> [INFO]  
#> [INFO] -- NONLINEAR SOLVER (nleqslv) -- 
#> [INFO]   Score tolerance:          1e-06 
#> [INFO]   Solving... 
#> [INFO]  
#> [INFO]   OK Converged 
#> [INFO]   Iterations:               4 
#> [INFO]   Termination code:         1 
#> [INFO]   Max |score|:              0.000000 
#> [INFO]   Final parameter estimates (scaled): 
#> [INFO]     (Intercept)          =  0.868226  [response intercept] 
#> [INFO]     y                    = -0.167347  [outcome -> response] 
#> [INFO]  
#> [INFO] -- VARIANCE ESTIMATION (Bootstrap) -- 
#> [INFO]   Bootstrap replications:   50 
#> [INFO]   OK Bootstrap complete 
#> [INFO]   Standard error:           0.068138 
#> [INFO]  
#> [RESULT] ============================================================ 
#> [RESULT]   ESTIMATION COMPLETE 
#> [RESULT] ============================================================ 
#> [RESULT]   Mean estimate:            -1.004595 
#> [RESULT]   Standard error:           0.068138 
#> [RESULT]   95% CI:                   [-1.138146, -0.871044] 
#> [INFO]  
#> [INFO]   Response model coefficients: 
#> [INFO]     (Intercept)         :  0.868226  (Intercept) 
#> [INFO]     y                   : -0.167347  (Effect of y on response prob.) 
#> [RESULT] ============================================================ 
#> NMAR Result (Exponential tilting)
#> -------------------------------
#> y mean: -1.004595 (0.068138)
#> Converged: TRUE 
#> Variance method: bootstrap 
#> Estimator: exponential_tilting 
#> Sum of design weights: 501 (respondents: 368)
#> 
#> Exptilt diagnostics:
#>   Loss value: 0.000000 -0.000000 
#>   Iterations: 4 
#>   Variance method: bootstrap 
#>   Bootstrap reps: 50 
#>   Stopping threshold: 1e-06
```
