# Multiply Robust Calibration

``` r

library(NMAR)
```

[`method_multirobust()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_multirobust.md)
combines several **pairs of models** (Han, 2018). Each pair has a
response model and a model of the outcome among respondents. The mean is
consistent if **both models of one pair** are correct. You do not have
to know which pair this is.

## Method

A pair determines the distribution of the outcome for nonrespondents, as
in *Exponential Tilting*, and so a mean m_k of the outcome in the full
sample. Let \mu_k(x) be the prediction of the outcome model for
respondents. Respondents get positive weights p_i with the sum 1 that
maximize \sum_i \log p_i and satisfy

\sum_i p_i\\ \mu_k(x_i) = m_k \quad \text{for every pair } k.

The estimate is \sum_i p_i y_i. The order of the pairs does not matter.

## Formula and pairs

- The formula is `y ~ a`, without `|`. `y` is `NA` for nonrespondents.
  The response models are estimated by calibration to the covariates
  `a`.
- `pairs` is a list. Each element is made with
  `model_pair(response = , outcome = )`, two one-sided formulas:
  - `response`, for example `~ y + x1`. The outcome must be written.
    Every response model needs an instrument: a covariate of the formula
    that is not in it, is related to `y` and does not affect response.
  - `outcome`, for example `~ x1 + x2`: covariates of the model of `y`
    among respondents.
- `link` and `family` are for all pairs;
  [`model_pair()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/model_pair.md)
  can have its own.

## Example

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
dat <- data.frame(y = ifelse(observed, y, NA), x1, x2)
```

Two pairs: in the first `x2` is the instrument, in the second `x1`.

``` r

pairs <- list(
  main = model_pair(response = ~ y + x1, outcome = ~ x1 + x2),
  other = model_pair(response = ~ y + x2, outcome = ~ x1)
)

set.seed(2)
fit <- nmar(y ~ x1 + x2, data = dat,
            method = method_multirobust(pairs = pairs, bootstrap_reps = 100))
summary(fit)
#> NMAR Result
#> ------------
#> Estimator: multiply robust calibration
#> Respondents: 915 of 1500
#> Mean of respondents: 0.771979
#> Mean of y: 1.009885 (se 0.045575, 95% CI: 0.920559, 1.099211)
#> Pairs of models and the mean that each implies:
#>   main: response y + x1 (logit), outcome x1 + x2 (gaussian): 1.002840
#>   other: response y + x2 (logit), outcome x1 (gaussian): 0.729685
#> Largest weight of a respondent: 0.35% of the total
#> 
#> Response models:
#>                     Estimate
#> main: (Intercept)   0.935850
#> main: y            -0.453733
#> main: x1            0.274257
#> other: (Intercept)  0.409084
#> other: y            0.063990
#> other: x2          -0.431730
```

The output shows the mean that each pair implies. Here they differ much,
so at least one pair is wrong. The estimate is close to that of the
correct pair, without being told which one it is.

Standard errors come from a bootstrap of all steps. Use
[`set.seed()`](https://rdrr.io/r/base/Random.html) to reproduce them,
and several hundred samples in an analysis. The default is 200. In 160
simulated samples of these data, with 50 bootstrap samples each, the 95%
intervals covered the true mean in 93%.

## What the pairs protect against

Bias and standard deviation in 300 simulated samples of the data above,
with normal errors and with skewed ones (exponential distribution). The
mean of respondents had a bias of -0.23.

|                                            |  normal errors |  skewed errors |
|--------------------------------------------|---------------:|---------------:|
| `main`                                     |  0.003 (0.043) | -0.034 (0.041) |
| `other`                                    | -0.282 (0.062) | -0.283 (0.058) |
| `main` and `other`                         |  0.004 (0.048) | -0.034 (0.042) |
| `method = "calib"`, correct response model |  0.003 (0.043) |  0.002 (0.054) |

- A wrong pair next to a correct one causes no bias here, but costs some
  precision. It can cost much more, see *When the pairs contradict each
  other*.
- **Both** models of a pair must be correct. With skewed errors the
  normal outcome model of `main` is wrong, and the estimate is biased
  although its response model is correct. `method = "calib"` and the
  default of `method = "exptilt"` need only the response model.

## Choosing the pairs

- Use few pairs, chosen with care. With one correct and two wrong pairs
  the standard deviation was about twice that of the correct pair alone
  in another simulation (0.10 against 0.05, 2000 units).
- The outcome models must differ. Two pairs with the same outcome model
  are an error.
- Look at the largest weight of a respondent in the output. If one
  respondent has several percent of the total, the estimate hardly
  becomes more precise with more data.

``` r

same <- list(model_pair(~ y + x1, ~ x1 + x2), model_pair(~ y, ~ x1 + x2))
nmar(y ~ x1 + x2, data = dat, method = method_multirobust(pairs = same, bootstrap_reps = 0))
#> Error:
#> ! not identified: the outcome models must give different predictions, but for respondents that of pair 2 is a linear combination of the others or constant.
```

## Other outcomes

`family` is [`gaussian()`](https://rdrr.io/r/stats/family.html),
[`binomial()`](https://rdrr.io/r/stats/family.html),
[`poisson()`](https://rdrr.io/r/stats/family.html) or `Gamma("log")`:

``` r

set.seed(5)
smoker <- rbinom(n, 1, plogis(0.5 * x1 + x2))
dat$smoker <- ifelse(runif(n) < plogis(1 + 0.3 * x1 - smoker), smoker, NA)
pairs_smoker <- list(
  main = model_pair(response = ~ smoker + x1, outcome = ~ x1 + x2),
  simple = model_pair(response = ~ smoker, outcome = ~ x2)
)
nmar(smoker ~ x1 + x2, data = dat,
     method = method_multirobust(pairs = pairs_smoker, family = binomial(), bootstrap_reps = 0))
#> NMAR Result
#> ------------
#> Estimator: multiply robust calibration
#> Respondents: 928 of 1500
#> Mean of respondents: 0.387931
#> Mean of smoker: 0.481116
#> Pairs of models and the mean that each implies:
#>   main: response smoker + x1 (logit), outcome x1 + x2 (binomial): 0.485314
#>   simple: response smoker (logit), outcome x2 (binomial): 0.455595
#> Largest weight of a respondent: 0.63% of the total
mean(smoker)
#> [1] 0.486
```

## When the pairs contradict each other

Now the second pair is the wrong one of the first example, with `x1` as
the instrument:

``` r

pairs_smoker$simple <- NULL
pairs_smoker$other <- model_pair(response = ~ smoker + x2, outcome = ~ x1)
nmar(smoker ~ x1 + x2, data = dat,
     method = method_multirobust(pairs = pairs_smoker, family = binomial(), bootstrap_reps = 0))
#> NMAR Result
#> ------------
#> Estimator: multiply robust calibration
#> Respondents: 928 of 1500
#> Mean of respondents: 0.387931
#> Mean of smoker: 0.287815
#> Pairs of models and the mean that each implies:
#>   main: response smoker + x1 (logit), outcome x1 + x2 (binomial): 0.485314
#>   other: response smoker + x2 (logit), outcome x1 (binomial): 0.248121
#> Largest weight of a respondent: 38% of the total
```

The means of the two pairs are far apart, and weights that satisfy both
conditions hardly exist. One respondent has more than a third of the
total weight, and the estimate is **useless**, although the first pair
is correct. In 200 simulated samples of these data the standard
deviation was 0.18, against 0.03 with the pairs `main` and `simple`, and
39 samples had no estimate. So always look at the means of the pairs and
at the largest weight. The function gives no warning.

## Limits

- Units must be independent: weights and survey designs are not
  supported.
- The covariates must be known for all units.
- If no positive weights satisfy the conditions, the estimate is `NA`,
  with a warning. Then the covariates predict the outcome badly, or the
  means of the pairs contradict each other. Remove a pair.
- The weights are made for the mean of `y`. Do not use them for other
  variables.
- [`nmar_diagnostics()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md)
  and the other tools do not work with this method. Check the instrument
  of each response model with `method = "calib"`.

If you have a validation sample without nonresponse, see
[`method_multibc()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_multibc.md).

## Reference

Han, P. (2018). Calibration and multiple robustness when data are
missing not at random. Statistica Sinica, 28(4), 1725-1740.
<https://doi.org/10.5705/ss.202015.0408>
