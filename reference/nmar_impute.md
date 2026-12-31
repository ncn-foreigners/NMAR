# Impute outcomes and covariates of nonrespondents

Draws values of the outcome for nonrespondents from their estimated
distribution given the covariates. If nothing is known about
nonrespondents, their covariates are imputed too.

## Usage

``` r
nmar_impute(object, M = 5L, covariates = c("observed", "impute"), seed = NULL)
```

## Arguments

- object:

  Result of
  [`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
  with
  [`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
  or
  [`method_selection`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md).

- M:

  Number of values for each nonrespondent.

- covariates:

  `"observed"`: use the covariates of the nonrespondents. `"impute"`:
  impute them too, see Details.

- seed:

  Seed of the random numbers.

## Value

A data frame with one row for each nonrespondent and imputation: `row`
(row of the data), `imp` (1 to `M`), `y` (outcome), the covariates of
the formula and, if these are imputed, `donor_row` (row of the donor,
for its other variables).

## Details

The distribution follows from the outcome model and the response model:
that of respondents, tilted by the odds of nonresponse. It differs from
the distribution of respondents with the same covariates, so the usual
imputation methods, which assume response at random, are not a
substitute.

**Nonrespondents without covariates** (Pfeffermann and Sikov, 2011,
Section 4). Fit
[`method_selection`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md)
with `totals` of the population and use `covariates = "impute"`. Each
nonrespondent gets all covariates of one respondent, the donor, drawn
with probability proportional to the odds of nonresponse given the
covariates (and to the sampling weight). The outcome is then drawn given
these covariates. The data need a row for each nonrespondent. Covariates
that are observed for some nonrespondents are not used. In 600 simulated
samples of 1500 units the means of imputed outcomes and covariates
differed from those of the nonrespondents by less than 0.01 on average.
Respondents' means differed by up to 1.1.

**Not proper multiple imputation.** All draws use the same estimated
coefficients. The variation between the `M` data sets does not contain
the uncertainty of the coefficients, and Rubin's rules give standard
errors that are too small. For the mean use the result of
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md),
for other statistics
[`nmar_replicate`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_replicate.md).

The values are on the scale of the outcome in the formula: with `log(y)`
apply [`exp()`](https://rdrr.io/r/base/Log.html) to them.

## References

Pfeffermann, D., and Sikov, A. (2011). Imputation and estimation under
nonignorable nonresponse in household surveys with missing covariate
information. Journal of Official Statistics, 27(2), 181–209.

## See also

[`predict.nmar_result_method`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/predict.nmar_result_method.md)
for expected values

## Examples

``` r
set.seed(1)
d <- data.frame(x1 = rnorm(500), x2 = rnorm(500))
d$y <- 1 + d$x1 + d$x2 + rnorm(500)
d$y[runif(500) > plogis(1.5 - 0.5 * d$y)] <- NA
fit <- nmar(y ~ x1 + x2 | x2, d, method = method_exptilt())
i <- nmar_impute(fit, M = 1, seed = 1)
d$y[i$row] <- i$y
mean(d$y)
#> [1] 1.035782

# Nothing is known about nonrespondents but the population totals
d <- data.frame(x1 = rnorm(2000), x2 = rnorm(2000))
d$y <- 1 + d$x1 + d$x2 + rnorm(2000)
totals <- c("(Intercept)" = 2000, x1 = sum(d$x1), x2 = sum(d$x2))
nonrespondent <- runif(2000) > plogis(1.5 - 0.5 * d$y)
colMeans(d[nonrespondent, ])
#>        x1        x2         y 
#> 0.3047254 0.2636001 1.8188472 
d[nonrespondent, ] <- NA
fit <- nmar(y ~ x1 + x2 | x2, d, method = method_selection(totals = totals))
i <- nmar_impute(fit, M = 5, covariates = "impute", seed = 1)
head(i)
#>   row imp         y         x1          x2 donor_row
#> 1   2   1 3.8856098  1.3396953 -0.01119679      1381
#> 2   5   1 3.1357961  1.6197007  0.57071014       253
#> 3   6   1 3.6229016  0.2927409  0.86540671      1112
#> 4   9   1 3.0278588  2.5472282 -0.39967120      1490
#> 5  12   1 1.4345136 -0.6820239 -0.42837439       369
#> 6  15   1 0.1672606  0.4459745 -1.15164548      1635
colMeans(i[c("x1", "x2", "y")])
#>        x1        x2         y 
#> 0.3299229 0.2735042 1.9296926 
```
