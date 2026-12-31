# Exponential Tilting for Categorical Outcomes

``` r

library(NMAR)
```

`method = "exptilt_categorical"` estimates the shares of the categories
of an outcome when response depends on the category. The equations are
in the vignette *Exponential Tilting for Categorical Outcomes: Theory*.

## Data

The data `voting` are the exit poll of Riddles, Kim and Im (2016):
numbers of votes and refusals by gender and age.

``` r

voting
#>   Gender Age_group Voted_A Voted_B Other Refusal Total
#> 1   Male     20-29      93     115     4      28   240
#> 2   Male     30-39     104     233     8      82   427
#> 3   Male     40-49     146     295     5      49   495
#> 4   Male       50+     560     350     3     174  1087
#> 5 Female     20-29     106     159     8      62   335
#> 6 Female     30-39     129     242     5      70   446
#> 7 Female     40-49     170     262     5      69   506
#> 8 Female       50+     501     218     7     211   937
```

The method needs one row for each combination of values, with the
outcome in one column, `NA` for refusals:

``` r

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
```

`counts = n` tells
[`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
how many persons each row stands for. Data with one row per person need
no counts.

## Formula

`y ~ a | b`: response depends on `y` and `b`. The covariates `a` that
stand only left of `|` are the instruments. They are related to `y`, but
do not affect response given `y` and `b`.

Here we assume that response depends on the vote and on gender, but not
on age: age is the instrument. For party A against all others:

``` r

polls$A <- factor(ifelse(polls$vote == "A", "A", "other"))
fit <- nmar(A ~ Age_group | Gender, data = polls, method = "exptilt_categorical", counts = n)
summary(fit)
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, categorical outcome, shares of respondents in cells
#> Response model: logit, Aother + GenderMale
#> Instruments: Age_group
#> Respondents: 3728 of 4473
#> Shares of A:
#>       Respondents Estimate       SE    2.5 %   97.5 %
#> A        0.485247 0.526158 0.013428 0.499791 0.552381
#> other    0.514753 0.473842 0.013428 0.447619 0.500209
#> 
#> Response model:
#>             Estimate Std. Error  z value Pr(>|z|)
#> (Intercept) 1.089538   0.109217 9.975884 0.000000
#> Aother      1.050549   0.352523 2.980087 0.002882
#> GenderMale  0.237471   0.082164 2.890227 0.003850
```

`fit$y_hat` and `fit$se` have one value for each category.

This fit shows how to use the function. It is not a good model for these
data: the likelihood ratio statistic against a model with a separate
response rate in every group is 26.6, and it was below 26 in all of 2593
samples simulated from the fitted model. One reason is that `other`
joins B with the small parties, which differ in response in the model
with three parties below. The standard error assumes that the model is
correct, so it is too small here.

## Boundary solutions

With three parties the model estimates that all voters of party B
responded. The response probability is then 1, at the boundary of its
range. The share of B is the smallest possible with these data, because
no refusal is assigned to B. There are no standard errors.

``` r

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

## Different effects of the outcome

By default the effect of the outcome on response is the same for all
values of `b`. With `interactions = TRUE` it differs. This is the fully
nonparametric approach of Riddles, Kim and Im (2016, Appendix 2). For
every value of `b` the instruments then need at least as many categories
as the outcome.

The choice of the instrument matters. With gender as the instrument, as
in the paper, `vote ~ Gender | Age_group` gives 48.8 percent for A
instead of 53.0. The data do not clearly reject either model.

The paper uses age in the response model and gender as the instrument.
Two genders are enough for party A against all others:

``` r

fit <- nmar(A ~ Gender | Age_group, data = polls, counts = n,
            method = method_exptilt_categorical(interactions = TRUE))
#> Warning: Boundary solution: all units of A (some groups), other (some groups)
#> are estimated to respond. Standard errors are not available (NA).
round(100 * fit$y_hat, 1)
#> [1] 51.7 48.3
```

The official result of party A was 51.2 percent, and the paper reports
51.0 percent (Table 10). It does not say how it treated the third
category.

## Many covariates

The distribution of the outcome among respondents is estimated by the
shares in all combinations of the covariates (`"cells"`), or by a
multinomial logit model (`"logit"`). Every combination with
nonrespondents needs respondents for `"cells"`. For many or continuous
covariates use `"logit"`:

``` r

fit <- nmar(A ~ Age_group | Gender, data = polls, counts = n,
            method = method_exptilt_categorical(outcome_model = "logit"))
round(cbind(share = fit$y_hat, se = fit$se), 3)
#>      share    se
#> [1,] 0.527 0.013
#> [2,] 0.473 0.013
```

## Survey designs

Survey weights are given in `weights`. With `counts` it is the weight of
one person of the row, here a different weight for each age group:

``` r

polls$w <- c(1, 1.5, 2, 1.2)[as.integer(factor(polls$Age_group))]
nmar(A ~ Age_group | Gender, data = polls, method = "exptilt_categorical", counts = n, weights = w)
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, categorical outcome, shares of respondents in cells
#> Response model: logit, Aother + GenderMale
#> Instruments: Age_group
#> Respondents: 3728 of 4473
#> Population size: 6315.3 (sum of weights)
#> Shares of A:
#>       Respondents Estimate       SE    2.5 %   97.5 %
#> A        0.463023 0.506925 0.013677 0.480118 0.533692
#> other    0.536977 0.493075 0.013677 0.466308 0.519882
```

A complex sample needs one row per person and is given as a design of
the `survey` package:

``` r

persons <- polls[rep(seq_len(nrow(polls)), polls$n), ]
design <- survey::svydesign(ids = ~1, strata = ~Age_group, weights = ~w, data = persons)
nmar(A ~ Age_group | Gender, data = design, method = "exptilt_categorical")
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, categorical outcome, shares of respondents in cells
#> Response model: logit, Aother + GenderMale
#> Instruments: Age_group
#> Respondents: 3728 of 4473
#> Population size: 6315.3 (sum of weights)
#> Shares of A:
#>       Respondents Estimate       SE    2.5 %   97.5 %
#> A        0.463023 0.506925 0.013482 0.480499 0.533312
#> other    0.536977 0.493075 0.013482 0.466688 0.519501
```

## Reference

Riddles, M. K., Kim, J. K., and Im, J. (2016). A
propensity-score-adjustment method for nonignorable nonresponse. Journal
of Survey Statistics and Methodology, 4(2), 215-245.
<https://doi.org/10.1093/jssam/smv047>
