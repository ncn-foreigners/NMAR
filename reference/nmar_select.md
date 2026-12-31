# Compare response models by their likelihood

Fits several response models by maximum likelihood, together with the
outcome model of the fit, and reports AIC, BIC and likelihood ratio
tests.

## Usage

``` r
nmar_select(object, ..., data = NULL)
```

## Arguments

- object:

  Result of
  [`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
  with
  [`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
  or
  [`method_selection`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md)
  (not `"heckman"`). It supplies the data, the outcome model and the
  link. The covariates of all nonrespondents must be observed.

- ...:

  Response models as one-sided formulas. Unlike in
  [`nmar`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md),
  the outcome must be written if response depends on it, for example
  `~ x + y + I(y^2)`. If the outcome is a transformation such as
  `log(y)`, write `.y` for it. Names of the arguments are labels. By
  default the response covariates without the outcome, with it, and with
  its square (not for binary outcomes).

- data:

  Data frame with the rows of the data of the fit, if the candidates
  have variables that are not in these data.

## Value

Object of class `"nmar_select"`: `table` (one row per model: parameters
of the response model, log-likelihood, AIC, BIC and the mean of the
outcome with expected values for nonrespondents), `tests` (nested
models) and `fits` (coefficients).

## Details

**Likelihood.** It is that of all observed data: who responded, and the
outcomes of respondents, given the covariates of all sampled units.

**What cannot be compared.** For every model in which response depends
on the outcome, there is one in which it depends on covariates only and
that fits the data equally well (Molenberghs et al., 2008). A better fit
of a model with the outcome than of one with further covariates is
therefore no evidence for NMAR. It rests on the instruments and on the
form of the models. The comparison is useful for models with the same
instruments, for example with and without a square or an interaction.
See
[`nmar_sensitivity`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_sensitivity.md)
for the alternatives.

**Survey designs and `informative = TRUE`.** The likelihood is then
weighted or its variance is that of the design. AIC has the penalty of
Lumley and Scott (2015), and the tests are corrected for the design (Rao
and Scott, 1984). BIC, also after Lumley and Scott, is reported only if
one candidate contains all others.

## References

Lumley, T., and Scott, A. (2015). AIC and BIC for modeling with complex
survey data. Journal of Survey Statistics and Methodology, 3(1), 1–18.
[doi:10.1093/jssam/smu021](https://doi.org/10.1093/jssam/smu021)

Molenberghs, G., Beunckens, C., Sotto, C., and Kenward, M. G. (2008).
Every missingness not at random model has a missingness at random
counterpart with equal fit. Journal of the Royal Statistical Society,
Series B, 70(2), 371–388.
[doi:10.1111/j.1467-9868.2007.00640.x](https://doi.org/10.1111/j.1467-9868.2007.00640.x)

Rao, J. N. K., and Scott, A. J. (1984). On chi-squared tests for
multiway contingency tables with cell proportions estimated from survey
data. The Annals of Statistics, 12(1), 46–60.
[doi:10.1214/aos/1176346391](https://doi.org/10.1214/aos/1176346391)

Sverchkov, M., and Pfeffermann, D. (2023). Response model selection in
small area estimation under not missing at random nonresponse. Calcutta
Statistical Association Bulletin, 75(2), 173–183.
[doi:10.1177/00080683231197291](https://doi.org/10.1177/00080683231197291)

## Examples

``` r
set.seed(1)
d <- data.frame(age = runif(1000, 25, 64), size = 1 + rpois(1000, 1.5))
d$y <- 7 + 0.03 * d$age - 0.1 * d$size + rnorm(1000, 0, 0.4)
d$y[runif(1000) > plogis(6.3 - 0.8 * d$y + 0.1 * d$size)] <- NA
fit <- nmar(y ~ age + size | size, d, method = method_exptilt())
nmar_select(fit, "without y" = ~ size, "with y" = ~ size + y, interaction = ~ size * y)
#> Response models compared on the observed likelihood (n = 1000, r = 515)
#> 
#>             par  logLik AIC diff. BIC diff.   mean
#> without y     2 -983.45     17.51     12.61 8.0340
#> with y        3 -973.69      0.00      0.00 8.1163
#> interaction   4 -973.11      0.84      5.75 8.1160
#> 
#> Likelihood ratio tests of nested models:
#>    smaller      larger    LR df  p.value
#>  without y      with y 19.51  1 9.99e-06
#>  without y interaction 20.67  2 3.25e-05
#>     with y interaction  1.16  1    0.282
#> 
#> A model with the outcome and one with further covariates can fit equally well;
#> the choice between them rests on the exclusion restriction, not on the data.
```
