# Extract strata factor

Looks for strata already materialized in the `survey.design` object.
When unavailable, attempts to reconstruct strata from the original
[`svydesign()`](https://rdrr.io/pkg/survey/man/svydesign.html) call.
When multiple stratification variables are supplied, their interaction
is used. A design without strata has none, and of a design with several
stages the strata of the first stage are used: for later stages `survey`
stores the clusters of the stage before as strata.

## Usage

``` r
el_extract_strata_factor(design)
```
