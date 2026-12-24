# Pair of models for multiply robust calibration

A response model and an outcome model that belong together, for the list
`pairs` of
[`multirobust_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/multirobust_engine.md).

## Usage

``` r
model_pair(response, outcome, link = NULL, family = NULL)

# S3 method for class 'nmar_model_pair'
print(x, ...)
```

## Arguments

- response:

  One-sided formula of the response model, such as `~ y + x1`. The
  outcome is written as in the main formula. Without it, response is at
  random given the covariates of the outcome model.

- outcome:

  One-sided formula with the covariates of the model of `y` among
  respondents.

- link, family:

  Link of the response model and family of the outcome model, if they
  are not those of the engine.

- x:

  A pair of models.

- ...:

  Unused.

## Value

An object of class `nmar_model_pair`.

## See also

[`multirobust_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/multirobust_engine.md)

## Examples

``` r
model_pair(response = ~ y + x2, outcome = ~ x1 + x2)
#> Response model: y + x2
#> Outcome model: x1 + x2
model_pair(~ y + x1, ~ x1, link = "probit", family = Gamma("log"))
#> Response model: y + x1 (probit)
#> Outcome model: x1 (Gamma)
```
