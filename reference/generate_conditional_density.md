# Fit the outcome density among respondents

The model is fitted on the numeric design matrix, so column names never
have to be valid R names. Design weights enter the coefficients and the
residual variance, so the density refers to the population. Columns
collinear in the whole sample are dropped.

## Usage

``` r
generate_conditional_density(model)
```

## Arguments

- model:

  An internal exptilt object
