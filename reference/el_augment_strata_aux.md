# Strata augmentation for survey designs

Augments the auxiliary design with strata dummies and appends
stratum-share means when user-supplied `auxiliary_means` are present.
Dummies already in the span of the auxiliaries and the intercept, such
as a stratum that also stands in the formula, are left out. Shares refer
to the sum of `weights_full`, so the weights must cover nonrespondents
too.

## Usage

``` r
el_augment_strata_aux(
  aux_design_full,
  strata_factor,
  weights_full,
  auxiliary_means
)
```
