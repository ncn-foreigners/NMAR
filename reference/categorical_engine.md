# Engine for categorical outcomes

Estimates the shares of the categories of an outcome with two or more
categories. Combines a response model that contains the outcome with the
distribution of the categories among respondents (Riddles, Kim and Im,
2016). Use it with
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

## Usage

``` r
categorical_engine(
  outcome_model = c("auto", "cells", "logit"),
  interactions = FALSE,
  link = c("logit", "probit", "cloglog"),
  variance = NULL,
  control = list()
)
```

## Arguments

- outcome_model:

  `"auto"`, `"cells"` or `"logit"`, see Details.

- interactions:

  If `TRUE`, the effect of the outcome on response differs between the
  values of `b`, as in
  [`exptilt_nonparam_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/exptilt_nonparam_engine.md).
  This needs more categories of the instruments.

- link:

  Link of the response model: `"logit"`, `"probit"` or `"cloglog"`.

- variance:

  For data frames: `"superpopulation"` (default) or `"finite"`. Survey
  designs use the design.

- control:

  List with any of `maxit` (iterations), `tol` (tolerance) and `n_gh`,
  `n_gl` (points of the numerical integration).

## Value

An engine object for
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).
The fitted object has one estimate per category: `y_hat` and `se` are
vectors, [`vcov()`](https://rdrr.io/r/stats/vcov.html) returns their
covariance matrix.

## Details

**Formula:** `y ~ a | b`. The response probability depends on `y`, which
is `NA` for nonrespondents, and on the covariates `b`. The distribution
of `y` among respondents depends on `a` and `b`. At least one covariate
must stand only left of `|` (instrument). All covariates must be
observed for nonrespondents. This order is the opposite of that in
[`exptilt_nonparam_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/exptilt_nonparam_engine.md),
where the covariates of the response model stand left of `|`.

The outcome is a factor or character variable; other outcomes are
converted to a factor. Tables of counts must have one row per unit, see
the examples.

**Outcome among respondents:**

- `"cells"`:

  the shares of the categories in every combination of the covariate
  values, without a model. Combinations with nonrespondents need
  respondents.

- `"logit"`:

  a multinomial logit model with the main effects of the covariates.

`"auto"` uses `"logit"` if any covariate is numeric and `"cells"`
otherwise.

**Assumptions:**

- The response model is correct.

- Instruments are related to `y`, but do not affect response given `y`
  and `b`. The number of combinations of covariate values must be at
  least the number of response parameters.

- For `"logit"`, the model of the outcome among respondents is correct.

**Boundary solutions.** With weak instruments or few nonrespondents the
solution often has response probability 1 for a category: its
coefficient is `Inf`, and a warning is given. The shares can still be
used. Their standard errors do not use this bound, so intervals are
mostly too wide rather than too short.

**Sample size.** The method needs large samples. In simulations with
three categories (four settings, 1500 units) the bias of a share was up
to 0.03, against 0.07 among respondents, and 21–55% of the samples had a
boundary solution. 95% intervals covered the true shares in 94–99% of
the samples. With 12,000 units the bias was below 0.005 and the coverage
92–98%.

Standard errors are analytic and include the estimation of both models.
Survey weights enter all equations. Shares are divided by the sum of the
weights.

## References

Riddles, M. K., Kim, J. K., and Im, J. (2016). A
propensity-score-adjustment method for nonignorable nonresponse. Journal
of Survey Statistics and Methodology, 4(2), 215–245.
[doi:10.1093/jssam/smv047](https://doi.org/10.1093/jssam/smv047)

## See also

[`tilt_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/tilt_engine.md)
for numeric outcomes

## Examples

``` r
# Exit poll: from counts to one row per voter, NA for refusals
data(voting)
parties <- c("Voted_A", "Voted_B", "Other", "Refusal")
polls <- data.frame(
  voting[rep(1:8, 4), c("Gender", "Age_group")],
  vote = rep(c("A", "B", "Other", NA), each = 8),
  n = unlist(voting[parties])
)
polls <- polls[rep(1:32, polls$n), ]

# Response depends on the vote and gender, age is the instrument. All voters of B
# are estimated to respond, hence the warning.
fit <- nmar(vote ~ Age_group | Gender, polls, engine = categorical_engine())
#> Warning: Boundary solution: all units of B are estimated to respond.
fit
#> NMAR Result
#> ------------
#> Estimator: tilting for a categorical outcome, shares of respondents in cells
#> Response model: logit, voteB + voteOther + GenderMale
#> Instruments: Age_group
#> Respondents: 3728 of 4473
#> Shares of vote:
#>       Respondents Estimate       SE     2.5 %   97.5 %
#> A        0.485247 0.529725 0.019658  0.491197 0.568253
#> B        0.502682 0.418958 0.043338  0.334017 0.503899
#> Other    0.012071 0.051317 0.030285 -0.008040 0.110674
#> Boundary solution: response probability 1 for B
confint(fit)
#>              2.5 %    97.5 %
#> A      0.491196820 0.5682528
#> B      0.334017207 0.5038992
#> Other -0.008039901 0.1106739
```
