# Wald confidence interval for NMAR results

The interval of a mean is symmetric. For shares of
[`method_exptilt_categorical`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt_categorical.md)
it is computed on the logit scale, so that it lies between 0 and 1.

## Usage

``` r
# S3 method for class 'nmar_result'
confint(object, parm, level = 0.95, ...)
```

## Arguments

- object:

  An object of class \`nmar_result\`.

- parm:

  Ignored.

- level:

  Confidence level.

- ...:

  Ignored.

## Value

A numeric matrix with confidence limits, one row per estimate.
