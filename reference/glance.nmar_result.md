# Glance summary for NMAR results

One-row diagnostics for NMAR fits.

## Usage

``` r
# S3 method for class 'nmar_result'
glance(x, ...)
```

## Arguments

- x:

  An object of class \`nmar_result\`.

- ...:

  Ignored.

## Value

A one-row data frame with diagnostics and metadata. With a categorical
outcome the estimate is `NA`: use `tidy()`.
