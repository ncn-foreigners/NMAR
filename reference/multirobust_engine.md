# Multiply robust calibration engine for NMAR

Combines several pairs of an outcome model and a response model (Han,
2018). The mean is consistent if both models of one pair are correct.
Use it with
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

## Usage

``` r
multirobust_engine(
  also_response = NULL,
  also_outcome = NULL,
  link = c("logit", "probit", "cloglog"),
  family = stats::gaussian(),
  bootstrap_reps = 200,
  control = list()
)
```

## Arguments

- also_response:

  One-sided formula or list of formulas: the response models of the
  other pairs, in the same order. One formula is used for all of them;
  by default it is the response model of the main formula. The outcome
  is written as in the main formula. Without it, response is at random
  given the covariates of the outcome model.

- also_outcome:

  One-sided formula or list of formulas: the outcome models of the other
  pairs.

- link:

  Link of the response model: `"logit"`, `"probit"` or `"cloglog"`.

- family:

  Family of the outcome models, e.g.
  [`gaussian()`](https://rdrr.io/r/stats/family.html),
  [`binomial()`](https://rdrr.io/r/stats/family.html),
  [`poisson()`](https://rdrr.io/r/stats/family.html) or `Gamma("log")`,
  or a list with one family for each pair.

- bootstrap_reps:

  Number of bootstrap samples; 0 for no standard error.

- control:

  List with any of `maxit` (iterations), `tol` (tolerance) and `n_gh`,
  `n_gl` (points of the numerical integration).

## Value

An engine object for
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

## Details

**Formula:** `y ~ a | b`. The first pair has a response model with `y`,
which is `NA` for nonrespondents, and `b`, and an outcome model for
respondents with `a` and `b`. Each formula in `also_outcome` adds a
pair. All covariates must be observed for nonrespondents.

**Method:** a pair determines the distribution of `y` for nonrespondents
and so a mean of `y`. Respondents get positive weights such that, for
every pair, the weighted mean of the outcome model's predictions equals
this mean. The estimate is the weighted mean of `y`.

**Assumptions:**

- Units are independent and identically distributed: survey designs are
  not supported.

- Both models of one pair are correct. A correct response model does not
  help if its outcome model is wrong;
  [`calib_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/calib_engine.md)
  and the default of
  [`tilt_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/tilt_engine.md)
  need the response model only.

- All response models are identified, also the wrong ones. Each needs an
  instrument: a covariate related to `y` that is not in the model and
  does not affect response given `y` and the model's covariates. They
  are estimated as in
  [`calib_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/calib_engine.md)
  with `reduce = "regression"`, by calibration to the covariates of the
  formula and their own.

- Weights as described above exist. The covariates must predict `y` well
  enough, and the means of the pairs must not contradict each other.

If there is no solution, the estimate is `NA` with a warning.

**Choice of the pairs:** the outcome models must differ, so in practice
at most one of them is correct. Use few pairs, chosen with care: wrong
pairs cost precision. One respondent can get a large share of the
weight, and then the estimate hardly becomes more precise with more
data. [`print()`](https://rdrr.io/r/base/print.html) shows the largest
share. Simulated bias of the mean, standard deviation and coverage of
95% intervals (500 samples, true mean 1.71):

|  |  |  |  |  |  |  |
|----|----|----|----|----|----|----|
|  | n = 500: bias | SD | coverage | n = 2000: bias | SD | coverage |
| one correct pair | 0.00 | 0.09 | 96% | 0.00 | 0.05 | 95% |
| one correct, one wrong pair | -0.01 | 0.12 | 98% | 0.00 | 0.06 | 96% |
| one correct, two wrong pairs | 0.00 | 0.15 | 97% | 0.01 | 0.10 | 91% |
| two pairs, both wrong | -0.24 | 0.11 | 41% | -0.24 | 0.05 | 0% |
| [`calib_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/calib_engine.md), correct | -0.01 | 0.09 | 95% | 0.00 | 0.05 | 96% |

In a second simulation a wrong pair next to the correct one made the
standard deviation 2–3 times larger, and with n = 500 there was no
solution in 2–4% of the samples.

The weights are made for the mean of `y`. Do not use them for other
variables. Standard errors come from a bootstrap of all steps, as in the
paper. Use [`set.seed()`](https://rdrr.io/r/base/Random.html) to
reproduce them.

## References

Han, P. (2018). Calibration and multiple robustness when data are
missing not at random. Statistica Sinica, 28(4), 1725–1740.
[doi:10.5705/ss.202015.0408](https://doi.org/10.5705/ss.202015.0408)

## See also

[`mbc_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/mbc_engine.md),
[`calib_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/calib_engine.md),
[`tilt_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/tilt_engine.md)

## Examples

``` r
set.seed(1)
x1 <- rnorm(1000)
x2 <- rnorm(1000)
y <- 1 + x1 + x2 + rnorm(1000)
y[runif(1000) > plogis(1.5 - 0.5 * y)] <- NA
d <- data.frame(y, x1, x2)
# second pair: response depends on y and x1, the outcome model has only x1
eng <- multirobust_engine(also_response = ~ y + x1, also_outcome = ~ x1,
                          bootstrap_reps = 20)
nmar(y ~ x1 + x2 | x2, d, engine = eng)
#> NMAR Result
#> ------------
#> Estimator: multiply robust calibration
#> Response model: logit, y + x2
#> Instruments: x1
#> Respondents: 681 of 1000
#> Mean of respondents: 0.521768
#> Mean of y: 0.997796 (se 0.083922, 95% CI: 0.833311, 1.162281)
#> Pairs of models and the mean that each implies:
#>   1. response y + x2; outcome x1 + x2 (gaussian): 1.062686
#>   2. response y + x1; outcome x1 (gaussian): 0.954233
#> Largest weight of a respondent: 1.8% of the total
```
