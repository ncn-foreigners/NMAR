# Exponential Tilting (Nonparametric)

``` r

library(NMAR)
```

## Overview

This vignette provides a practical guide to the Nonparametric
Exponential Tilting estimator for handling nonignorable nonresponse
(NMAR) in survey data. This method implements the “Fully Nonparametric
Approach” detailed in Appendix 2 of Riddles, Kim, and Im (2016)

The Nonparametric Exponential Tilting engine estimates Not Missing at
Random (NMAR) bias using aggregated categorical data (contingency
tables). Unlike other engines in this package, **it does not process
individual rows** (microdata) but summary counts per stratum.

## Input Data

This estimator is specifically designed for scenarios where: - **Data is
Aggregated**: The input consists of respondent and nonrespondent counts
per stratum, rather than microdata. - **Variables are Categorical**:
Both the outcome of interest and the auxiliary covariates are discrete

### Required Structure:

- **Stratification Columns**: Categorical variables defining the groups
  (e.g., `Gender`, `Age_group`)
- **Outcome Counts**: Columns representing counts of different outcomes
  (e.g., `Voted_A`, `Voted_B`, `Other`)
- **Refusal Count**: A column indicating the number of nonresponses
  (e.g., `Refusal`)

``` r

# Test data (Riddles 2016)
head(voting)
#>   Gender Age_group Voted_A Voted_B Other Refusal Total
#> 1   Male     20-29      93     115     4      28   240
#> 2   Male     30-39     104     233     8      82   427
#> 3   Male     40-49     146     295     5      49   495
#> 4   Male       50+     560     350     3     174  1087
#> 5 Female     20-29     106     159     8      62   335
#> 6 Female     30-39     129     242     5      70   446
```

## Engine Configuration

The `exptilt_nonparam_engine` specifies the column containing
nonrespondent counts and sets convergence criteria for the EM algorithm.

The model is specified via a two-part formula: `Outcome_Counts` ~
`Response_Covariates` \| `Instrument`: - **LHS**: Sum of outcome
columns. - **RHS**: Covariates influencing response probability (left of
\|) and the instrumental variable (right of \|)

As in the paper, response depends on age and the vote, and gender is the
instrument. The model is identified only if, in every age group, the
instrument has at least as many categories as the outcome. Gender has
two, so we compare party A with all others. With three parties the
engine warns that the model is not identified.

``` r

np_em_config <- exptilt_nonparam_engine(
  refusal_col = "Refusal",
  max_iter = 5000 # Maximum EM iterations; EM is slow on these data
)

voting$Not_A <- voting$Voted_B + voting$Other
em_formula <- Voted_A + Not_A ~ Age_group | Gender

results_em_np <- nmar(formula = em_formula, data = voting, engine = np_em_config, trace_level = 0)
```

## Results

The data_final object returns the reconstructed population. The
algorithm redistributes those counts into the outcome columns based on
the estimated nonresponse odds. These adjusted counts allow for the
direct calculation of corrected population proportions

``` r

print(results_em_np$data_final)
#>    Voted_A    Not_A Age_group Gender
#> 1  93.0000 147.0000     20-29   Male
#> 2 104.0084 322.9916     30-39   Male
#> 3 194.9997 300.0003     40-49   Male
#> 4 734.0000 353.0000       50+   Male
#> 5 106.0000 229.0000     20-29 Female
#> 6 129.0086 316.9914     30-39 Female
#> 7 238.9997 267.0003     40-49 Female
#> 8 712.0000 225.0000       50+ Female

votes <- c("Voted_A", "Not_A")
round(100 * rbind(
  respondents = colSums(voting[votes]) / sum(voting[votes]),
  adjusted = colSums(results_em_np$data_final[votes]) / sum(voting$Total)
), 1)
#>             Voted_A Not_A
#> respondents    48.5  51.5
#> adjusted       51.7  48.3
```

The official result for party A was 51.2 percent. The paper reports 51.0
percent (Table 10); it does not say how it treated the third category.

The engine gives no standard errors.

Beyond the adjusted data, the result object contains diagnostic
information and intermediate matrices used in the EM algorithm. These
can be inspected to assess convergence and model internals.

Key components include: - `$fit_stats`: Contains the number of
iterations performed the convergence status, and whether the model is
identified. - `$loss_value`: The final sum of absolute differences in
the odds matrix, indicating the precision of convergence relative to
tol_value. - `$p_hat_y_given_x_matrix`: The estimated conditional
probabilities of the outcome given covariates, calculated from the
respondent data. - `$n_y_x_matrix` and `$m_x_vec`: The internally used
matrices for weighted respondent and nonrespondent counts, respectively.

``` r

print(results_em_np$fit_stats)
#> $iterations
#> [1] 919
#> 
#> $converged
#> [1] TRUE
#> 
#> $identified
#> [1] TRUE
```

## Survey designs

The engine supports survey.design objects. When provided, the algorithm
extracts sampling weights and scales the observed counts prior to the EM
procedure, ensuring estimates reflect the target population.

``` r

# Example: Integration with the survey package
if (requireNamespace("survey", quietly = TRUE)) {
  library(survey)

# Simulate sampling weights
  set.seed(42)

  des <- svydesign(ids = ~1, weights = abs(rnorm(nrow(voting), mean = 1, sd = 0.05)), data = voting)

  fit_survey <- nmar(
    formula = em_formula,
    data = des,
    engine = np_em_config,
    trace_level = 0
  )

  print(fit_survey$data_final)
}
#> Loading required package: grid
#> Loading required package: Matrix
#> Loading required package: survival
#> 
#> Attaching package: 'survey'
#> The following object is masked from 'package:graphics':
#> 
#>     dotchart
#>     Voted_A    Not_A Age_group Gender
#> 1  99.37496 157.0765     20-29   Male
#> 2 101.07173 313.8720     30-39   Male
#> 3 198.54016 305.4473     40-49   Male
#> 4 757.22606 364.1700       50+   Male
#> 5 108.14262 233.6289     20-29 Female
#> 6 128.32413 315.3093     30-39 Female
#> 7 257.06230 287.1792     40-49 Female
#> 8 708.63014 223.9351       50+ Female
```
