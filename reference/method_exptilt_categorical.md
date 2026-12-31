# Exponential tilting for categorical outcomes

Estimates the shares of the categories of an outcome with two or more
categories. Combines a response model that contains the outcome with the
distribution of the categories among respondents (Riddles, Kim and Im,
2016). Use it with
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

## Usage

``` r
method_exptilt_categorical(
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
  values of `b`. With `outcome_model = "cells"` this is the fully
  nonparametric approach of Riddles, Kim and Im (2016, Appendix 2). It
  needs more categories of the instruments.

- link:

  Link of the response model: `"logit"`, `"probit"` or `"cloglog"`.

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
The fitted object has one estimate per category: `y_hat` and `se` are
vectors, [`vcov()`](https://rdrr.io/r/stats/vcov.html) returns their
covariance matrix.

## Details

**Formula:** `y ~ a | b`. The response probability depends on `y`, which
is `NA` for nonrespondents, and on the covariates `b`. The distribution
of `y` among respondents depends on `a` and `b`. At least one covariate
must stand only left of `|` (instrument). All covariates must be
observed for nonrespondents.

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
coefficient is `Inf`, and a warning is given. The share of this category
is then the smallest possible with these data: no nonrespondent belongs
to it. Standard errors are `NA`: at the bound the estimates are not
approximately normal.

**Sample size.** The method needs large samples. In simulations with
three categories (four settings, 1500 units) the bias of a share was up
to 0.03, against 0.07 among respondents, and 21–55% of the samples had a
boundary solution, so no standard errors. With 12,000 units the bias was
below 0.005. In other simulations (five settings, 1000 and 3000 units)
the 95% intervals of solutions that were not at the boundary covered the
true shares in 96–99% of the samples: they are too wide rather than too
short.

Standard errors are analytic and include the estimation of both models.
Survey weights enter all equations. Shares are divided by the sum of the
weights. Confidence intervals are computed on the logit scale, so they
lie between 0 and 1.

**Weights.** The shares use expected values for nonrespondents.
[`weights()`](https://rdrr.io/r/stats/weights.html) gives the sampling
weights divided by the response probabilities, for other statistics.
Shares computed with these weights are slightly different.

## References

Riddles, M. K., Kim, J. K., and Im, J. (2016). A
propensity-score-adjustment method for nonignorable nonresponse. Journal
of Survey Statistics and Methodology, 4(2), 215–245.
[doi:10.1093/jssam/smv047](https://doi.org/10.1093/jssam/smv047)

## See also

[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
for numeric outcomes

## Examples

``` r
# Exit poll: one row for each combination with the number of voters, NA for refusals
data(voting)
parties <- c("Voted_A", "Voted_B", "Other", "Refusal")
polls <- data.frame(
  voting[rep(1:8, 4), c("Gender", "Age_group")],
  vote = rep(c("A", "B", "Other", NA), each = 8),
  n = unlist(voting[parties])
)
head(polls)
#>   Gender Age_group vote   n
#> 1   Male     20-29    A  93
#> 2   Male     30-39    A 104
#> 3   Male     40-49    A 146
#> 4   Male       50+    A 560
#> 5 Female     20-29    A 106
#> 6 Female     30-39    A 129

# We assume that response depends on the vote and gender, but not on age: age is the
# instrument. This is a choice, the data cannot prove it. Riddles, Kim and Im (2016) use
# gender as the instrument, vote ~ Gender | Age_group. All voters of B are estimated to
# respond, hence the warning.
fit <- nmar(vote ~ Age_group | Gender, polls, method = "exptilt_categorical", counts = n)
#> Warning: Boundary solution: all units of B are estimated to respond. The share of B is the smallest possible with these data. Standard errors are not available (NA).
fit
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
confint(fit)
#>        2.5 % 97.5 %
#> A         NA     NA
#> B         NA     NA
#> Other     NA     NA
```
