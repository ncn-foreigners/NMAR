
<!-- README.md is generated from README.Rmd. Please edit that file -->

# NMAR <img src="logo.png" align="right" height="120" alt="NMAR" />

<!-- badges: start -->

[![CRAN
status](https://www.r-pkg.org/badges/version/NMAR)](https://CRAN.R-project.org/package=NMAR)
[![CRAN
downloads](https://cranlogs.r-pkg.org/badges/grand-total/NMAR)](https://cran.r-project.org/package=NMAR)
[![CRAN monthly
downloads](https://cranlogs.r-pkg.org/badges/NMAR)](https://cran.r-project.org/package=NMAR)
[![Codecov test
coverage](https://codecov.io/gh/ncn-foreigners/NMAR/graph/badge.svg)](https://app.codecov.io/gh/ncn-foreigners/NMAR)
[![R-CMD-check](https://github.com/ncn-foreigners/NMAR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/ncn-foreigners/NMAR/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

## Basic information

The goal of this package is to estimate population means when
nonresponse depends on the values that are missing (not missing at
random, NMAR, or nonignorable nonresponse). For example, people with
high incomes may refuse to report them more often. Available methods:

- calibration weighting (Chang and Kott, 2008; Kott and Liao, 2017),
- empirical likelihood (Qin, Leung and Shao, 2002),
- exponential tilting (Riddles, Kim and Im, 2016; Morikawa and Kim,
  2021), also for outcomes with several categories,
- semiparametric response models (Kim and Yu, 2011; Shao and Wang,
  2016),
- selection models (Heckman, 1979; Pfeffermann and Sikov, 2011),
- multiple bias calibration (Cho, Kim and Qiu, 2025),
- multiply robust calibration (Han, 2018),
- induced logistic regression (Li, Qin and Liu, 2023).

The package allows for:

- data frames and complex designs from the `survey` package,
- known population totals or totals estimated from the sample,
- logit, probit and cloglog links in the response model,
- analytic or bootstrap standard errors.

Details of the methods and their assumptions are on the help pages and
in the vignettes: <https://ncn-foreigners.ue.poznan.pl/NMAR/>.

## Installation

Install the stable version from
[CRAN](https://CRAN.R-project.org/package=NMAR)

``` r
install.packages("NMAR")
```

or the development version from
[GitHub](https://github.com/ncn-foreigners/NMAR)

``` r
pak::pkg_install("ncn-foreigners/NMAR")
```

## Basic idea

A sample $S$ of $n$ units consists of $r$ respondents and $n - r$
nonrespondents. The auxiliary variables $\boldsymbol{X}$ and design
weights $d$ are known for all units, the target variable $Y$ only for
respondents.

| Sample |  | Auxiliary variables $\boldsymbol{X}$ | Target variable $Y$ | Design weights $d$ |
|----|---:|:--:|:--:|:--:|
| Respondents ($R = 1$) | $1$ | $\checkmark$ | $\checkmark$ | $\checkmark$ |
|  | … | $\checkmark$ | $\checkmark$ | $\checkmark$ |
|  | $r$ | $\checkmark$ | $\checkmark$ | $\checkmark$ |
| Nonrespondents ($R = 0$) | $r + 1$ | $\checkmark$ | ? | $\checkmark$ |
|  | … | $\checkmark$ | ? | $\checkmark$ |
|  | $n$ | $\checkmark$ | ? | $\checkmark$ |

Response depends on $Y$ itself, for example

$$P(R = 1 \mid \boldsymbol{X}, Y) = \text{logit}^{-1}(\gamma_0 + \boldsymbol{X}_2^T \boldsymbol{\gamma}_x + \gamma_y Y).$$

The parameters are identified with an **instrument** $\boldsymbol{X}_1$:
a variable that is related to $Y$, but does not affect response given
$Y$ and $\boldsymbol{X}_2$. The data cannot confirm this assumption.

## Basic functionalities

All estimators are called through `nmar()`:

``` r
nmar(y ~ x1 + x2 | x2, data = data, method = "calib")
nmar(y ~ x1 + x2 | x2, data = data, method = method_calib(link = "probit")) # with options
```

- `y` is `NA` for nonrespondents.
- Left of `|` are the covariates of the outcome model, or the ones used
  for calibration.
- Right of `|` are the covariates of the selection (response) model. It
  always contains `y` too: `y ~ x1 + x2 | x2` and `y ~ x1 + x2 | y + x2`
  are the same model. Leaving out `y` does not mean response at random.
- The instrument `x1` stands only left of `|`; in Heckman’s model only
  right of it.

`method_multibc()` and `method_multirobust()` combine several models.
They take them as a list, and the formula is `y ~ x1 + x2`.

| Method | Besides the response model it needs | Outcome | Standard errors |
|----|----|----|----|
| `method_calib()` | nothing | any | analytic |
| `method_el()` | nothing | any | analytic |
| `method_exptilt()` | model of $Y$ among respondents | normal, log-normal, exponential, binary, count, gamma, others with `nmar_family()` | analytic, or bootstrap |
| `method_semiparametric()` | nothing; covariates can affect response in any form | numeric, binary | analytic |
| `method_selection()` | model of $Y$ in the full sample | normal, binary, count, gamma, others with `nmar_family()` | analytic |
| `method_multibc()` | several response models, normal model of $Y$, validation sample | continuous | bootstrap |
| `method_multirobust()` | several pairs of a response model and a model of $Y$ among respondents | normal, binary, count, gamma | bootstrap |
| `method_induced_logit()` | linear model of $Y$ among respondents, errors independent of $\boldsymbol{X}$ | continuous | bootstrap |
| `method_exptilt_categorical()` | shares of $Y$ among respondents in cells, or their multinomial logit model | categorical | analytic |

With as many instruments as needed, as in the examples below,
`method_el()` and `method_calib()` give the same estimates. With more
instruments they weigh them differently.

## Which method to choose?

All methods in this table need an instrument and a correct response
model. `method_multibc()` needs one correct model in its list,
`method_multirobust()` one pair in which both models are correct. The
methods differ in what else they use:

| Your data or aim | Method |
|----|----|
| Final weights for the whole questionnaire, without a model of the outcome | `"calib"` or `"el"` |
| Only population totals of the covariates are known, not the values of nonrespondents | `"calib"`, `"el"` or `"selection"` with totals |
| Covariates of nonrespondents are known and predict the outcome well | `"exptilt"` |
| Covariates may affect response in a way that is not linear on the logit scale | `"semiparametric"` |
| The outcome has several categories | `"exptilt_categorical"` |
| Imputed values for nonrespondents, also of their covariates | `"selection"` with `nmar_impute()` |
| A covariate affects response, but not the outcome | `method_selection("heckman")` |
| Several response models are plausible | `method_multirobust()`; `method_multibc()` with a validation sample |

If you are not sure, start with `"calib"`, check the instrument with
`nmar_diagnostics()`, and compare the result with `"exptilt"`. If the
means differ by much more than their standard errors, one of the models
or the instrument is probably wrong.

### What if there is no instrument?

|  | `nmar_index()` | `method_exptilt(identification = "model")` |
|----|----|----|
| Result | a range of means, for given strengths of the dependence of response on `y` | one mean |
| Outcome | continuous or binary | count, skewed or binary, with a continuous covariate |
| Rests on | normal distribution, covariates that predict `y` | exact form of both models; a small error in one of them can give a large bias |

Start with `nmar_index()` (Little et al., 2020). The second way (Beppu
et al., 2026) is only as good as its two models. Its intervals should
come from `nmar_weak_ci()`. See [the example below](#no-instrument).

### Weights or imputation?

A method can estimate the mean in two ways: weight the respondents, or
also use expected values of `y` for the nonrespondents, given their
covariates and the fact that they did not respond. The data are not
changed in either case.

| Method | The mean uses | `weights()` | Weighted mean of respondents is the reported mean | `nmar_impute()` |
|----|----|:--:|:--:|:--:|
| `"calib"`, `"el"` | weights | yes | yes |  |
| `method_multibc()`, `method_multirobust()` | weights | yes | yes |  |
| `"selection"` | weights | yes | yes | yes |
| `method_selection(imputation = TRUE)`, `method_selection("heckman")` | expected values | yes | no | yes |
| `"exptilt"` | weights and expected values | yes | no | yes |
| `method_exptilt(expectation = "fractional")` | weights | yes | yes |  |
| `"semiparametric"`, `"exptilt_categorical"` | weights and expected values | yes | no |  |
| `"induced_logit"` | the model only | no |  |  |

Where the answer is “no” in the fourth column, use the reported mean for
`y`, and the weights for other variables. [How to extract the
weights](#extracting-weights-and-imputed-values) is shown below.

## Example code

### Auxiliary variables are known for nonrespondents

<table class="table">

<tr>

<th>

Estimator
</th>

<th>

Example code
</th>

</tr>

<tr>

<td>

Calibration weighting
</td>

<td>

``` r
nmar(
  y ~ x1 + x2 | x2,
  data = data,
  method = "calib"
)
```

</td>

</tr>

<tr>

<td>

Empirical likelihood
</td>

<td>

``` r
nmar(
  y ~ x1 + x2 | x2,
  data = data,
  method = "el"
)
```

</td>

</tr>

<tr>

<td>

Exponential tilting, Morikawa and Kim (normal outcome, logit link)
</td>

<td>

``` r
nmar(
  y ~ x1 + x2 | x2,
  data = data,
  method = method_exptilt(score = "morikawa")
)
```

</td>

</tr>

<tr>

<td>

Exponential tilting, Riddles, Kim and Im
</td>

<td>

``` r
nmar(
  y ~ x1 + x2 | x2,
  data = data,
  method = method_exptilt(score = "riddles", family = gaussian())
)
```

</td>

</tr>

<tr>

<td>

Semiparametric response model: any function of <code>x2</code>
</td>

<td>

``` r
nmar(
  y ~ x1 | x2,
  data = data,
  method = "semiparametric"
)
```

</td>

</tr>

<tr>

<td>

Selection model by calibration, weighted mean
</td>

<td>

``` r
nmar(
  y ~ x1 + x2 | x2,
  data = data,
  method = "selection"
)
```

</td>

</tr>

<tr>

<td>

Selection model by calibration, imputed values for nonrespondents
</td>

<td>

``` r
nmar(
  y ~ x1 + x2 | x2,
  data = data,
  method = method_selection(imputation = TRUE)
)
```

</td>

</tr>

<tr>

<td>

Selection model by maximum likelihood
</td>

<td>

``` r
nmar(
  y ~ x1 + x2 | x2,
  data = data,
  method = method_selection(estimator = "likelihood")
)
```

</td>

</tr>

<tr>

<td>

Heckman’s model (instrument right of <code>\|</code>)
</td>

<td>

``` r
nmar(
  y ~ x2 | x1 + x2,
  data = data,
  method = method_selection(estimator = "heckman")
)
```

</td>

</tr>

<tr>

<td>

Multiple bias calibration with a validation sample
</td>

<td>

``` r
nmar(
  y ~ x1 + x2,
  data = data,
  method = method_multibc(
    response = list(~ y + x2, ~ y + x1, ~ x1 + x2),
    validation = validation
  )
)
```

</td>

</tr>

<tr>

<td>

Multiply robust calibration with two pairs of models
</td>

<td>

``` r
nmar(
  y ~ x1 + x2,
  data = data,
  method = method_multirobust(pairs = list(
    main = model_pair(response = ~ y + x2, outcome = ~ x1 + x2),
    simple = model_pair(response = ~ y + x1, outcome = ~ x1)
  ))
)
```

</td>

</tr>

<tr>

<td>

Shares of a categorical outcome
</td>

<td>

``` r
nmar(
  vote ~ region + age | age,
  data = data,
  method = "exptilt_categorical"
)
```

</td>

</tr>

<tr>

<td>

Induced logistic regression
</td>

<td>

``` r
nmar(
  y ~ x1 + x2 | x2,
  data = data,
  method = method_induced_logit(variance_method = "bootstrap")
)
```

</td>

</tr>

</table>

### Only population totals are known

<table class="table">

<tr>

<th>

Estimator
</th>

<th>

Example code
</th>

</tr>

<tr>

<td>

Calibration weighting
</td>

<td>

``` r
nmar(
  y ~ x1 + x2 | x2,
  data = data,
  method = method_calib(
    totals = c("(Intercept)" = N, x1 = tx1, x2 = tx2)
  )
)
```

</td>

</tr>

<tr>

<td>

Empirical likelihood
</td>

<td>

``` r
nmar(
  y ~ x1 + x2 | x2,
  data = data,
  method = method_el(
    auxiliary_means = c(x1 = tx1 / N, x2 = tx2 / N)
  )
)
```

</td>

</tr>

<tr>

<td>

Selection model by calibration
</td>

<td>

``` r
nmar(
  y ~ x1 + x2 | x2,
  data = data,
  method = method_selection(
    totals = c("(Intercept)" = N, x1 = tx1, x2 = tx2)
  )
)
```

</td>

</tr>

</table>

Totals can also come from another survey: give its `survey` design, or
estimates with their variances in `nmar_totals()`. For `method_el()`
give the result of `survey::svymean()`. The standard errors then include
the sampling error of the other survey.

Sampling weights of a data frame are given in `weights`. A complex
sample (strata, clusters, finite population correction) is given as a
`survey` design in `data`:

``` r
nmar(y ~ x1 + x2 | x2, data = data, method = "calib", weights = w)

design <- survey::svydesign(ids = ~psu, strata = ~h, weights = ~w, data = data)
nmar(y ~ x1 + x2 | x2, data = design, method = "calib")
```

## Exponential tilting: Riddles or Morikawa?

`method_exptilt()` offers two scores. Both use the same response model
and the same model for the outcome among respondents, but they need the
outcome model for different things:

- **Riddles, Kim and Im (2016)** replace the unknown values of
  nonrespondents by their expectation under the outcome model, tilted by
  the response model. If the outcome model is wrong, these values are
  wrong too, and so are the response model and the mean.
- **Morikawa and Kim (2021)** solve
  $\sum_i (1 - R_i / p_i) g(\boldsymbol{x}_i) = 0$. If the response
  model is correct, $1 - R_i / p_i$ has mean zero for any function $g$.
  The outcome model only serves to choose a good $g$: a wrong one costs
  precision, but causes no bias.

Results of 400 simulated samples with $n = 2000$ and a normal outcome
model:

| Errors of respondents | Riddles: bias | 95% CI coverage | Morikawa: bias | 95% CI coverage |
|----|---:|---:|---:|---:|
| normal | 0.002 | 94% | 0.002 | 95% |
| right-skewed | -0.037 | 78% | 0.003 | 97% |
| left-skewed | 0.067 | 60% | 0.001 | 93% |

So Morikawa–Kim is the default where it is available: a normal outcome
model with a logit link. Riddles–Kim–Im is used for other outcomes and
links. In small samples it can still have the smaller error: with
right-skewed errors and $n = 500$ its root mean squared error was 0.080,
against 0.098 for Morikawa–Kim. Neither method protects against a wrong
response model.

The Riddles–Kim–Im equations need expectations for the nonrespondents.
By default they are integrals over the outcome model.
`expectation = "fractional"` uses weighted means over the outcomes of
respondents, as in the paper, with bootstrap standard errors. This also
works for skewed outcomes where the integral does not exist, and is the
default for them:

``` r
nmar(
  income ~ x1 + x2 | x2,
  data = data,
  method = method_exptilt(family = "lognormal")
)
```

In large samples the outcomes of respondents are replaced by a grid of
points; `exact = TRUE` uses all of them. The 32,291 households of
`hbsurvey` with positive income and expenditure take 3 seconds without
standard errors, and the grid has 216 points.

## Examples

Simulate example data from the following paper: Kim, Jae Kwang, and
Zhonglei Wang. “Sampling techniques for big data analysis.”
International Statistical Review 87 (2019): S177-S191 \[section 5.2\].
It is the population used in the README of
[`nonprobsvy`](https://github.com/ncn-foreigners/nonprobsvy). Here we
draw a simple random sample in which response depends on the target
variables.

``` r
library(survey)
library(NMAR)

set.seed(1234567890)
N <- 1e6 ## 1000000
n <- 1000
x1 <- rnorm(n = N, mean = 1, sd = 1)
x2 <- rexp(n = N, rate = 1)
epsilon <- rnorm(n = N) # rnorm(N)
y1 <- 1 + x1 + x2 + epsilon
y2 <- 0.5*(x1 - 0.5)^2 + x2 + epsilon
p1 <- exp(1.5 + x2 - 0.5*y1)/(1 + exp(1.5 + x2 - 0.5*y1))
p2 <- exp(1 + 0.5*x2 - 0.5*y2)/(1 + exp(1 + 0.5*x2 - 0.5*y2))
population <- data.frame(x1, x2, y1, y2, p1, p2, base_w_srs = N/n, pop_size = N)

sample_srs <- population[sample(1:N, size = n), ]
full_sample <- sample_srs[, c("y1", "y2")]
sample_srs$y1[rbinom(n, 1, sample_srs$p1) == 0] <- NA
sample_srs$y2[rbinom(n, 1, sample_srs$p2) == 0] <- NA
```

Means of the population, of the full sample (unknown in practice) and of
respondents. The last ones are too low.

``` r
round(rbind(
  population = colMeans(population[, c("y1", "y2")]),
  sample = colMeans(full_sample),
  respondents = colMeans(sample_srs[, c("y1", "y2")], na.rm = TRUE)
), 3)
#>                y1    y2
#> population  2.996 1.623
#> sample      3.080 1.669
#> respondents 2.894 1.352
```

Declare `svydesign` object with `survey` package

``` r
sample_prob <- svydesign(ids = ~1, weights = ~base_w_srs, data = sample_srs,
                         fpc = ~pop_size)
```

Calibration weighting. Response depends on `y1` and `x2`; `x1` is the
instrument.

``` r
result_calib <- nmar(y1 ~ x1 + x2 | x2, data = sample_prob, method = "calib")
summary(result_calib)
#> NMAR Result
#> ------------
#> Estimator: calibration weighting
#> Response model: logit, y1 + x2
#> Instruments: x1
#> Respondents: 657 of 1000
#> Population size: 1000000 (sum of weights)
#> Mean of respondents: 2.894125
#> Mean of y1: 3.139469 (se 0.066614, 95% CI: 3.008750, 3.270189)
#> 
#> Response model:
#>              Estimate Std. Error   t value Pr(>|t|)
#> (Intercept)  1.593079   0.248776  6.403676        0
#> y1          -0.610396   0.092590 -6.592445        0
#> x2           1.100378   0.154334  7.129844        0
```

The same with known population totals

``` r
totals <- c("(Intercept)" = N, x1 = sum(x1), x2 = sum(x2))
nmar(y1 ~ x1 + x2 | x2, data = sample_prob, method = method_calib(totals = totals))
#> NMAR Result
#> ------------
#> Estimator: calibration weighting
#> Response model: logit, y1 + x2
#> Instruments: x1
#> Respondents: 657 of 1000
#> Population size: 1000000 (given), sum of weights: 1000000
#> Mean of respondents: 2.894125
#> Mean of y1: 3.069371 (se 0.060842, 95% CI: 2.949978, 3.188763)
```

Exponential tilting. The outcome model contains `x1` and `x2`.

``` r
nmar(y1 ~ x1 + x2 | x2, data = sample_prob, method = "exptilt")
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, Morikawa-Kim score
#> Response model: logit, y1 + x2
#> Instruments: x1
#> Respondents: 657 of 1000
#> Population size: 1000000 (sum of weights)
#> Mean of respondents: 2.894125
#> Mean of y1: 3.141492 (se 0.065809, 95% CI: 3.012351, 3.270632)
```

Selection model

``` r
nmar(y1 ~ x1 + x2 | x2, data = sample_prob, method = "selection")
#> NMAR Result
#> ------------
#> Estimator: selection model, calibration
#> Response model: logit, y1 + x2
#> Instruments: x1
#> Respondents: 657 of 1000
#> Population size: 1000000 (sum of weights)
#> Mean of respondents: 2.894125
#> Mean of y1: 3.139469 (se 0.066614, 95% CI: 3.008750, 3.270189)
```

All of them for both variables. A linear outcome model fits `y1`, but
not `y2`. Maximum likelihood relies on it most.

``` r
estimators <- list(
  calib = method_calib(),
  exptilt_morikawa = method_exptilt(score = "morikawa"),
  exptilt_riddles = method_exptilt(score = "riddles"),
  semiparametric = method_semiparametric(),
  selection = method_selection(),
  selection_imputation = method_selection(imputation = TRUE),
  selection_likelihood = method_selection(estimator = "likelihood")
)
results <- sapply(estimators, function(e) {
  a <- nmar(y1 ~ x1 + x2 | x2, data = sample_prob, method = e)
  b <- nmar(y2 ~ x1 + x2 | x2, data = sample_prob, method = e)
  c(y1 = a$y_hat, se_y1 = se(a), y2 = b$y_hat, se_y2 = se(b))
})
round(t(results), 3)
#>                         y1 se_y1    y2 se_y2
#> calib                3.139 0.067 1.738 0.085
#> exptilt_morikawa     3.141 0.066 1.752 0.097
#> exptilt_riddles      3.133 0.064 1.747 0.095
#> semiparametric       3.134 0.063 1.750 0.092
#> selection            3.139 0.067 1.738 0.085
#> selection_imputation 3.132 0.066 1.670 0.070
#> selection_likelihood 3.145 0.067 1.911 0.196
```

An outcome with several categories: the exit poll `voting`. The data
have one row for each combination of values, and `counts` gives the
number of voters. We assume that response depends on the vote and
gender, but not on age: age is the instrument. This is a choice, the
data cannot prove it. Riddles, Kim and Im (2016) use gender as the
instrument (`vote ~ Gender | Age_group`), which gives 49% for A, 42% for
B and 9% for others. In both models all voters of B are estimated to
respond. This is a boundary solution: the share of B is the smallest
possible with these data, and there are no standard errors.

``` r
parties <- c("Voted_A", "Voted_B", "Other", "Refusal")
polls <- data.frame(
  voting[rep(1:8, 4), c("Gender", "Age_group")],
  vote = rep(c("A", "B", "Other", NA), each = 8),
  n = unlist(voting[parties])
)
nmar(vote ~ Age_group | Gender, data = polls, method = "exptilt_categorical", counts = n)
#> Warning: Boundary solution: all units of B are estimated to respond. The share
#> of B is the smallest possible with these data. Standard errors are not
#> available (NA).
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, categorical outcome, shares of respondents in cells
#> Response model: logit, voteB + voteOther + GenderMale
#> Instruments: Age_group
#> Respondents: 3728 of 4473
#> Shares of vote:
#>       Respondents Estimate SE  2.5 % 97.5 %
#> A        0.485247 0.529725 NA     NA     NA
#> B        0.502682 0.418958 NA     NA     NA
#> Other    0.012071 0.051317 NA     NA     NA
#> Boundary solution: response probability 1 for B; no standard errors
```

Results support `summary()`, `coef()`, `confint()`, `se()`, `weights()`,
`fitted()`, `tidy()` and `glance()`.

## Extracting weights and imputed values

`weights()` gives one weight for each respondent, in the order of the
data. The weights contain the design weights and the correction for
nonresponse. They sum to 1, or with `scale = "population"` to the size
of the population:

``` r
respondent <- !is.na(sample_srs$y1)
sample_srs$weight <- 0
sample_srs$weight[respondent] <- weights(result_calib, scale = "population")

sum(sample_srs$weight)
#> [1] 1e+06
weighted.mean(sample_srs$y1[respondent], sample_srs$weight[respondent])
#> [1] 3.139469
result_calib$y_hat
#> [1] 3.139469
```

These weights can be used for other variables observed for the
respondents. Standard errors computed with them as if they were design
weights ignore that they were estimated. Use `nmar_replicate()` instead,
see the next section.

`nmar_impute()` draws values for the nonrespondents, here five for each:

``` r
result_exptilt <- nmar(y1 ~ x1 + x2 | x2, data = sample_prob, method = "exptilt")
head(nmar_impute(result_exptilt, M = 5, seed = 1))
#>   row imp        y         x1         x2
#> 1   6   1 2.939410  1.8990991 0.24031294
#> 2  10   1 3.625126  1.8900349 0.15251581
#> 3  14   1 2.031243  1.3256255 0.08421392
#> 4  18   1 3.622484 -0.1773975 0.72443007
#> 5  19   1 5.424368  3.4551771 0.31972690
#> 6  22   1 3.186536  0.8194010 1.65267722
```

## Checking a result and using it for other statistics

| Question | Function | `calib` | `el` | `exptilt` | `selection` |
|----|----|:--:|:--:|:--:|:--:|
| Is the instrument strong enough? Do extra totals agree with the model? | `nmar_diagnostics()` | x | x | x | x |
| Which interval is valid with a weak instrument? | `nmar_weak_ci()` | x | x | x | x |
| What if the instrument affects response directly? | `nmar_sensitivity()` | x | x | x | x |
| How large is the bias of assuming response at random? | `nmar_bias()` | x | x | x | x |
| Other statistics: domains, quantiles, regressions | `nmar_replicate()` | x | x | x | x |
| Does the outcome model fit? | `nmar_gof()` |  |  | x | x |
| Which response model fits better? | `nmar_select()` |  |  | x | x |
| Imputed outcomes and covariates of nonrespondents | `nmar_impute()` |  |  | x | x |
| Bootstrap from the fitted model | `nmar_boot()` |  |  | x | x |

For `method_selection()` some of them need `estimator = "calibration"`,
the default.

The instrument is strong (F well above 10):

``` r
nmar_diagnostics(result_calib)
#> Diagnostics for the response model
#> 
#> First-stage F for the excluded covariates (x1):
#>   F(1, 999) = 187, partial correlation with y 0.663
#> Over-identification (3 totals):
#>   not available: as many known totals as response parameters: nothing to test 
#> Weights w/p: smallest p 0.15, largest share of the total 0.00665, effective sample size 582 of 657
```

The mean if `x1` had a direct effect on response, up to the point where
response does not depend on `y1` (`phi = 0`):

``` r
nmar_sensitivity(result_calib)
#> Sensitivity to the exclusion restriction
#> 
#> Direct effects on response: delta = kappa * (x1 = 0.924)
#> kappa is the direct effect per unit of y1 predicted by these covariates;
#> compare gamma_y = -0.61 (SE 0.093) at kappa = 0.
#> phi is the scale of proxy pattern-mixture analysis: 1 = no direct effect (exclusion
#> restriction), 0 = no effect of y1 (response at random); NA outside [0, 1].
#> 
#>   kappa  phi gamma_y   mean  lower  upper strength
#>  -0.615 0.00   0.000 2.9352 2.8112 3.0593     0.56
#>  -0.502 0.25  -0.111 2.9714 2.8467 3.0960     0.46
#>  -0.368 0.50  -0.245 3.0154 2.8897 3.1411     0.34
#>  -0.204 0.75  -0.407 3.0701 2.9426 3.1975     0.19
#>   0.000 1.00  -0.610 3.1395 3.0089 3.2700     0.00
#> 
#> Union of the 95% intervals over this range:
#>      lower  upper
#> mean 2.811 3.2702
#> 
#> strength: SD of the direct effect in the linear predictor, given the response-model
#> covariates. For comparison: x2 1.1, y1 0.87.
#> 
#> Change of the estimates if one covariate has a direct effect of strength 0.1:
#>      mean
#> x1 0.0375
```

A replicate design with the final weights gives other statistics with
functions of the `survey` package. Their standard errors include the
estimation of the response model.

``` r
result_rep <- nmar_replicate(result_calib, refit = FALSE, seed = 1)
svymean(~ y1 + I(y1 > 3), result_rep$design)
#>                   mean     SE
#> y1             3.13947 0.0615
#> I(y1 > 3)FALSE 0.48294 0.0197
#> I(y1 > 3)TRUE  0.51706 0.0197
svyby(~ y1, ~ x1 > 1, result_rep$design, svymean)
#>       x1 > 1       y1         se
#> FALSE  FALSE 2.308274 0.08043168
#> TRUE    TRUE 3.933032 0.08782208
```

### Nothing is known about nonrespondents

Pfeffermann and Sikov (2011) impute the outcome and the covariates of
nonrespondents. They need population totals and, in the data, a row for
each nonrespondent. Here we delete the covariates of nonrespondents:

``` r
nonrespondent <- is.na(sample_srs$y1)
sample_missing <- sample_srs
sample_missing[nonrespondent, c("x1", "x2")] <- NA
design_missing <- svydesign(ids = ~1, weights = ~base_w_srs, data = sample_missing,
                            fpc = ~pop_size)

result_selection <- nmar(y1 ~ x1 + x2 | x2, data = design_missing,
                         method = method_selection(imputation = TRUE, totals = totals))
result_selection
#> NMAR Result
#> ------------
#> Estimator: selection model, calibration
#> Response model: logit, y1 + x2
#> Instruments: x1
#> Respondents: 657 of 1000
#> Population size: 1000000 (given), sum of weights: 1000000
#> Mean of respondents: 2.894125
#> Mean of y1: 3.062949 (se 0.058210, 95% CI: 2.948721, 3.177177)

imputed <- nmar_impute(result_selection, M = 5, covariates = "impute", seed = 1)
head(imputed)
#>   row imp        y        x1         x2 donor_row
#> 1   6   1 1.539649 0.8265005 0.06101658       199
#> 2  10   1 3.495973 1.9858472 0.73265411       313
#> 3  14   1 4.044622 1.5376907 0.51981873       158
#> 4  18   1 6.748174 1.7254621 2.95748557       291
#> 5  19   1 4.288473 1.1705525 0.91651719       916
#> 6  22   1 2.361896 1.3160144 0.56067701       759
```

Means of nonrespondents, true and imputed, and of respondents:

``` r
true <- cbind(y1 = full_sample$y1, sample_srs[, c("x1", "x2")])
round(rbind(
  nonrespondents = colMeans(true[nonrespondent, ]),
  imputed = colMeans(imputed[, c("y", "x1", "x2")]),
  respondents = colMeans(true[!nonrespondent, ])
), 3)
#>                   y1    x1    x2
#> nonrespondents 3.437 1.358 0.789
#> imputed        3.456 1.326 0.781
#> respondents    2.894 0.853 1.126
```

### No instrument

Suppose that both covariates can affect response. `nmar_index()` gives
the mean if response depends on the covariates only (`phi = 0`), on `y1`
only (`phi = 1`), or on both (Little et al., 2020):

``` r
nmar_index(y1 ~ x1 + x2, data = sample_prob)
#> Indices of nonignorable nonresponse, normal proxy pattern-mixture model
#> 
#> Outcome: y1
#> Respondents: 657 of 1000, their mean 2.8941
#> Correlation of the outcome and its proxy: 0.83
#> 
#>  phi   mean  lower  upper    bias    SMUB    SMAB
#>  0.0 2.9388 2.8244 3.0533 -0.0447 -0.0256  0.0000
#>  0.5 2.9478 2.8341 3.0616 -0.0537 -0.0307 -0.0051
#>  1.0 2.9587 2.8439 3.0734 -0.0645 -0.0369 -0.0113
#> 
#> phi: response depends on the covariates only (0), equally on both (0.5), on the outcome only (1)
#> Union of the 95% intervals: 2.8244 to 3.0734
```

All three means are below that of the full sample, 3.080. The reason is
a limit of the index: in these data `x2` raises response and `y1` lowers
it, and the index does not cover opposite effects. The methods above do,
but need `x1` as the instrument.

If the outcome is a count, the form of the two models can identify the
mean (Beppu et al., 2026). Here response falls with the number of
visits, and the true mean is that of all values:

``` r
set.seed(1)
visits <- data.frame(x = rnorm(2000))
visits$y <- rpois(2000, exp(0.5 + 0.8 * visits$x))
true_mean <- mean(visits$y)
visits$y[runif(2000) > plogis(2 - 0.4 * visits$y)] <- NA

result_model <- nmar(y ~ x | x, data = visits,
                     method = method_exptilt(family = poisson(), identification = "model"))
#> Warning: Weak identification: E(y | x) is almost linear in the covariates of
#> the response model (F = 21). The estimate is unstable. Use the intervals of
#> nmar_weak_ci().
result_model
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, maximum likelihood
#> Response model: logit, y + x
#> Identified by the form of the models, F = 21 (see nmar_weak_ci())
#> Respondents: 1444 of 2000
#> Mean of respondents: 1.628809
#> Mean of y: 2.438113 (se 0.102561, 95% CI: 2.237097, 2.639130)
c(true = true_mean, response_at_random = mean(ifelse(
  is.na(visits$y), exp(predict(glm(y ~ x, poisson, visits), visits)), visits$y)))
#>               true response_at_random 
#>           2.348000           2.053692
nmar_weak_ci(result_model)
#> Identification-robust 95% confidence sets (Anderson-Rubin)
#> 
#> Outcome model and response model together
#> F of the outcome model = 21.5
#> 
#>                      robust                     Wald
#> gamma_y     (-0.4715, -0.2585)             (-0.4684, -0.2581)
#> mean        (2.194, 2.699)                 (2.237, 2.639)
#> 
#> Test of gamma_y = 0: AR = 35.9, df = 1, p = 2.1e-09
```

## References

- Beppu, K., Choi, J., Morikawa, K., and Im, J. (2026). Identifying
  enhanced generalized linear model estimation with nonignorable missing
  outcomes. Journal of the Royal Statistical Society Series A, 189(3),
  1546-1568. <https://doi.org/10.1093/jrsssa/qnaf129>
- Chang, T., and Kott, P. S. (2008). Using calibration weighting to
  adjust for nonresponse under a plausible model. Biometrika, 95(3),
  555-571. <https://doi.org/10.1093/biomet/asn022>
- Cho, S., Kim, J. K., and Qiu, Y. (2025). Multiple bias calibration for
  valid statistical inference under nonignorable nonresponse.
  Biometrics, 81(2), ujaf044. <https://doi.org/10.1093/biomtc/ujaf044>
- Han, P. (2018). Calibration and multiple robustness when data are
  missing not at random. Statistica Sinica, 28(4), 1725-1740.
  <https://doi.org/10.5705/ss.202015.0408>
- Heckman, J. J. (1979). Sample selection bias as a specification error.
  Econometrica, 47(1), 153-161. <https://doi.org/10.2307/1912352>
- Kott, P. S., and Liao, D. (2017). Calibration weighting for
  nonresponse that is not missing at random. Journal of Survey
  Statistics and Methodology, 5(2), 159-174.
  <https://doi.org/10.1093/jssam/smx003>
- Li, P., Qin, J., and Liu, Y. (2023). Instability of Inverse
  Probability Weighting Methods and a Remedy for Nonignorable Missing
  Data. Biometrics, 79(4), 3215-3226.
  <https://doi.org/10.1111/biom.13881>
- Little, R. J. A., West, B. T., Boonstra, P. S., and Hu, J. (2020).
  Measures of the degree of departure from ignorable sample selection.
  Journal of Survey Statistics and Methodology, 8(5), 932-964.
  <https://doi.org/10.1093/jssam/smz023>
- Morikawa, K., and Kim, J. K. (2021). Semiparametric optimal estimation
  with nonignorable nonresponse data. The Annals of Statistics, 49(5),
  2991-3014. <https://doi.org/10.1214/21-AOS2070>
- Pfeffermann, D., and Sikov, A. (2011). Imputation and estimation under
  nonignorable nonresponse in household surveys with missing covariate
  information. Journal of Official Statistics, 27(2), 181-209.
- Qin, J., Leung, D., and Shao, J. (2002). Estimation with survey data
  under nonignorable nonresponse or informative sampling. Journal of the
  American Statistical Association, 97(457), 193-200.
  <https://doi.org/10.1198/016214502753479338>
- Riddles, M. K., Kim, J. K., and Im, J. (2016). A
  propensity-score-adjustment method for nonignorable nonresponse.
  Journal of Survey Statistics and Methodology, 4(2), 215-245.
  <https://doi.org/10.1093/jssam/smv047>

## Getting help

If you encounter a clear bug, please file an issue with a minimal
reproducible example on
[GitHub](https://github.com/ncn-foreigners/NMAR/issues)

## Citation

If you use NMAR in academic work, please cite the package and the
relevant method paper(s):

``` r
citation("NMAR")
```

## Authors and acknowledgments

Research grant: [OPUS 20
\#2020/39/B/HS4/00941](https://ncn-foreigners.ue.poznan.pl/)

- [Maciej Beręsewicz](https://github.com/berenz)
- [Igor Kołodziej](https://github.com/IgorKolodziej)
- [Mateusz Iwaniuk](https://github.com/Iwaniukooo11)
