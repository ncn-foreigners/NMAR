# Further distributions for the outcome model

Turns a distribution of the package distributions3 into a family for
`family` of
[`method_exptilt`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
and
[`method_selection`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md),
for example the negative binomial or the beta distribution.

## Usage

``` r
nmar_family(
  dist,
  link = "identity",
  aux = NULL,
  fixed = NULL,
  start = NULL,
  name = NULL
)
```

## Arguments

- dist:

  Function that returns a distribution of distributions3. It must accept
  vectors.

- link:

  Link of the first parameter: a name or the result of
  [`make.link`](https://rdrr.io/r/stats/make.link.html).

- aux:

  Named vector with the links of the other parameters. Default: `"log"`.

- fixed:

  Named list of parameters that are not estimated.

- start:

  Named vector of starting values of the other parameters. Default: 1.

- name:

  Name for the output.

## Value

Object of class `"nmar_family"`.

## Details

The first argument of `dist` is the parameter that depends on the
covariates. All others are constants that are estimated, unless they are
given in `fixed`.

**Heavy tails.** With
[`method_exptilt()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
the distribution of nonrespondents exists only if the mean of \\1/p\\ is
finite for given covariates. For the logit link \\\exp(-\gamma_y Y)\\
must have a finite mean, \\\gamma_y\\ the coefficient of the outcome.
This fails for heavy tails, such as the log-normal distribution, if
response falls with the outcome. With
[`method_selection()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md)
the distribution exists, but the weighted mean has no finite variance
under the same condition. Both give a warning. For a skewed outcome it
is often more plausible that response depends on its logarithm: write
`log(y)` in the formula and use
[`nmar_replicate`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_replicate.md)
for the mean of `y`.

## Examples

``` r
# negative binomial distribution with mean mu
nb <- nmar_family(function(mu, size) distributions3::NegativeBinomial(mu = mu, size = size),
                link = "log")
# beta distribution with mean mu and precision phi
nmar_family(function(mu, phi) distributions3::Beta(mu * phi, (1 - mu) * phi), link = "logit")
#> Family Beta (distribution object), link: logit
#> Constant parameters: phi (log)

set.seed(1)
d <- data.frame(x = rnorm(800), v = rbinom(800, 1, 0.5))
d$y <- rnbinom(800, mu = exp(1 + 0.4 * d$x + 0.1 * d$v), size = 2)
d$y[runif(800) > plogis(1.2 - 0.2 * d$y)] <- NA
nmar(y ~ x + v | v, d, method = method_exptilt(family = nb))
#> NMAR Result
#> ------------
#> Estimator: exponential tilting, Riddles-Kim-Im score
#> Response model: logit, y + v
#> Instruments: x
#> Respondents: 495 of 800
#> Mean of respondents: 2.654545
#> Mean of y: 3.114936 (se 0.252905, 95% CI: 2.619252, 3.610620)
```
