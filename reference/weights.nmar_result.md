# Extract weights from an \`nmar_result\`

Return analysis weights stored in an \`nmar_result\` as either
probability-scale (summing to 1) or population-scale (summing to
\`sample\$n_total\`). The function normalizes stored masses and attaches
informative attributes.

## Usage

``` r
# S3 method for class 'nmar_result'
weights(object, scale = c("probability", "population"), ...)
```

## Arguments

- object:

  An \`nmar_result\` object.

- scale:

  One of \`"probability"\` (default) or \`"population"\`.

- ...:

  Additional arguments (ignored).

## Value

Numeric vector of weights with length equal to the number of
respondents.

## Details

The mean of the outcome with these weights is the reported mean for
[`method_calib`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_calib.md),
[`method_el`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_el.md),
[`method_multibc`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_multibc.md),
[`method_multirobust`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_multirobust.md)
and
[`method_selection`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md)
without imputation.
[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md),
[`method_semiparametric`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_semiparametric.md),
[`method_exptilt_categorical`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt_categorical.md)
and
[`method_selection`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md)
with imputation also use expected values for nonrespondents, so there
both means differ.
[`method_induced_logit`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_induced_logit.md)
has no weights; the result is `numeric(0)`.

The weights are in the order of the respondents in the data and contain
the sampling weights. For standard errors that include their estimation
use
[`nmar_replicate`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_replicate.md).
