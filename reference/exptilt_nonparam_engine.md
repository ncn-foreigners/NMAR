# Nonparametric exponential tilting engine for NMAR

Constructs a configuration for the nonparametric exponential tilting
estimator under nonignorable nonresponse. This engine implements the
"Fully Nonparametric Approach" from **Appendix 2** of Riddles et al.
(2016). The estimator uses an Expectation-Maximization (EM) algorithm to
directly estimate the nonresponse odds \\O(x_1, y)\\ for aggregated,
categorical data.

## Usage

``` r
exptilt_nonparam_engine(refusal_col = "", max_iter = 20000, tol_value = 1e-06)
```

## Arguments

- refusal_col:

  character; the column name in `data` that contains the aggregated
  counts of non-respondents (refusals).

- max_iter:

  integer; the maximum number of iterations for the EM algorithm.

- tol_value:

  numeric; the convergence tolerance for the EM algorithm. The loop
  stops when the sum of absolute changes in the odds matrix is less than
  this value. EM can be slow: the `voting` data need up to 3000
  iterations, tables with a weak instrument more. A warning is given
  when `max_iter` is reached first.

## Value

An engine object of class
`c("nmar_engine_exptilt_nonparam","nmar_engine")`. This is a
configuration list; it is not a fit. Pass it to
[nmar](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).

## Details

This engine is designed for cases where all variables (outcomes \\Y\\,
response predictors \\X_1\\, and instrumental variables \\X_2\\) are
categorical, and the input `data` is pre-aggregated into strata.

The method assumes an instrumental variable \\X_2\\ is available. The
response probability is assumed to depend on \\X_1\\ and \\Y\\, but
*not* on \\X_2\\. In the formula \\X_1\\ stands left of `|` and \\X_2\\
right of it.

The model is identified if, for every value of \\X_1\\, the instrument
has at least as many categories as the outcome and the distribution of
the outcome differs between them. Otherwise a warning is given, because
the estimate depends on the starting value. Cells with nonrespondents
but no respondents are an error. Standard errors are not available:
[`categorical_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/categorical_engine.md)
with `interactions = TRUE` gives the same estimates with standard
errors.

The EM algorithm iteratively solves for the nonresponse odds: \$\$
O^{(t+1)}(x_1^\*, y^\*) = \frac{M\_{y^\*x_1^\*}^{(t)}}{N\_{y^\*x_1^\*}}
\$\$ where \\M\_{y^\*x_1^\*}^{(t)}\\ is the expected count of
non-respondents (calculated in the E-step) and \\N\_{y^\*x_1^\*}\\ is
the observed count of respondents for a given stratum \\(x_1, y)\\.

The final output from the
[`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
call is an object containing `data_final`, an aggregated data frame
where the original 'refusal' counts have been redistributed into the
outcome columns (e.g., 'Voted_A', 'Voted_B') as expected non-respondent
counts.

## References

Minsun Kim Riddles, Jae Kwang Kim, Jongho Im A
Propensity-score-adjustment Method for Nonignorable Nonresponse *Journal
of Survey Statistics and Methodology*, Volume 4, Issue 2, June 2016,
Pages 215–245. (See **Appendix 2** for this specific method).

## Examples

``` r
# Exit poll of Riddles et al. (2016, Table 9). As in the paper, response depends
# on age and the vote, and gender is the instrument. Two genders can identify two
# outcomes, so parties other than A are taken together.
data(voting)
voting$Not_A <- voting$Voted_B + voting$Other

fit <- nmar(
  Voted_A + Not_A ~ Age_group | Gender,
  data = voting,
  engine = exptilt_nonparam_engine(refusal_col = "Refusal")
)

# Respondents and expected nonrespondents
fit$data_final
#>    Voted_A    Not_A Age_group Gender
#> 1  93.0000 147.0000     20-29   Male
#> 2 104.0084 322.9916     30-39   Male
#> 3 194.9997 300.0003     40-49   Male
#> 4 734.0000 353.0000       50+   Male
#> 5 106.0000 229.0000     20-29 Female
#> 6 129.0086 316.9914     30-39 Female
#> 7 238.9997 267.0003     40-49 Female
#> 8 712.0000 225.0000       50+ Female
# Share of party A: 51.7%, official result 51.2%, respondents 48.5%
colSums(fit$data_final[c("Voted_A", "Not_A")]) / sum(voting$Total)
#>   Voted_A     Not_A 
#> 0.5168827 0.4831173 
```
