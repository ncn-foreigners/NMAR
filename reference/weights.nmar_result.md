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
[`calib_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/calib_engine.md),
[`el_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/el_engine.md),
[`mbc_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/mbc_engine.md),
[`multirobust_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/multirobust_engine.md),
[`exptilt_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/exptilt_engine.md)
and
[`selection_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/selection_engine.md)
without imputation.
[`tilt_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/tilt_engine.md),
[`categorical_engine`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/categorical_engine.md)
and imputation use expected values for nonrespondents, so there both
means differ slightly.
