# Checks of an NMAR result: instruments, extra totals and weights

Shows how well the data identify the effect of the outcome on response,
whether extra totals agree with the response model, and how unequal the
weights are.

## Usage

``` r
nmar_diagnostics(object)
```

## Arguments

- object:

  Result of
  [`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
  with
  [`method_calib`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_calib.md),
  [`method_el`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_el.md),
  [`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
  or
  [`method_selection`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md)
  (not `"heckman"`).

## Value

Object of class `"nmar_diagnostics"`: lists `first_stage` and `J`,
`weights` (smallest response probability, largest weight and its share,
effective sample size), `rcond` (condition of the equations of
[`method_selection()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md))
and, where available, `el_ratio` and `informative` (statistic, degrees
of freedom, p-value).

## Details

**Strength of the instruments.** The effect of the outcome on response
is identified only if the instruments (covariates that are not in the
response model) predict `y` given the covariates of the response model.
The F statistic measures this among respondents, with weights \\w
F'/F^2\\, \\F\\ the response probability (for the logit link \\w (1 - p)
/ p\\). With F below 10, a rule of thumb for linear instrumental
variables, the usual confidence intervals are unreliable. Use
[`nmar_weak_ci`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_weak_ci.md)
then. The same holds if the instrument is a nonlinear term, such as
`x1:x2`: in simulations in which it was not related to `y`, F was below
10 in 175 of 176 samples. With several covariates in the response model
that have no total, as
[`method_el`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_el.md)
allows, F for the outcome alone has no meaning and is `NA`. For
`method_exptilt(identification = "model")` F measures the part of the
expected outcome that is not linear in the covariates of the response
model. It should be above 30, see
[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md).

**Extra totals.** With more totals than response parameters, the J test
checks whether one response model can reproduce all of them. A small
p-value speaks against the response model, for example because an
instrument affects response directly. A large one does not prove the
model: the test cannot detect errors that other values of the
coefficients make up for. With a survey design the p-value uses the F
distribution.
[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
uses no totals, so there is no such test.

**Sampling weights.** If the weights are unequal and the outcome model
is fitted without them, a test shows whether the weights are related to
the outcome given the covariates (Pfeffermann, 1993). A small p-value
calls for `informative = TRUE` in
[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
or
[`method_selection`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md),
or shows a wrong outcome model.

## References

Pfeffermann, D. (1993). The role of sampling weights when modeling
survey data. International Statistical Review, 61(2), 317–337.
[doi:10.2307/1403631](https://doi.org/10.2307/1403631)

## See also

[`nmar_weak_ci`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_weak_ci.md),
[`nmar_sensitivity`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_sensitivity.md)

## Examples

``` r
set.seed(1)
d <- data.frame(age = runif(1000, 25, 64), size = 1 + rpois(1000, 1.5))
d$y <- 7 + 0.03 * d$age - 0.1 * d$size + rnorm(1000, 0, 0.4)
d$y[runif(1000) > plogis(6.3 - 0.8 * d$y + 0.1 * d$size)] <- NA
fit <- nmar(y ~ age + size | size, d, method = method_calib())
nmar_diagnostics(fit)
#> Diagnostics for the response model
#> 
#> First-stage F for the excluded covariates (age):
#>   F(1, 512) = 198, partial correlation with y 0.56
#> Over-identification (3 totals):
#>   not available: as many known totals as response parameters: nothing to test 
#> Weights w/p: smallest p 0.229, largest share of the total 0.00436, effective sample size 482 of 515
```
