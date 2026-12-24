# Empirical Likelihood Theory for NMAR

This article describes what
[`el_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/el_engine.md)
computes. For usage see the article “Empirical Likelihood”.

## Notation

| Symbol | Meaning |
|----|----|
| \\y_i\\ | outcome, observed if \\R_i = 1\\ |
| \\u_i\\ | variables of the response model: \\1\\, \\y_i\\ and the variables right of `\|` |
| \\x_i\\, \\\mu\\ | auxiliary variables left of `\|` and their means |
| \\c_i = (1, x_i - \mu)\\ | calibration variables |
| \\d_i\\ | design weights, 1 for data frames |
| \\N\\ | population size (`n_total`), by default \\\sum d_i\\ |
| \\T = (N, 0, \ldots, 0)\\ | totals of \\c_i\\ |
| \\n_R\\, \\n_0\\ | number of respondents and of nonrespondents, \\n = n_R + n_0\\ |
| \\p_i = F(u_i'\beta)\\ | response probability, \\F\\ logistic or normal |

If `auxiliary_means` are not given, \\\mu\\ is the (weighted) mean of
the sample.

## The likelihood

Take \\d_i = 1\\, so \\N = n\\. Qin, Leung and Shao (2002) give the
respondents the probabilities \\f_i\\ and maximize

\\ \prod\_{R_i = 1} p_i f_i \\ (1 - W)^{n_0} \quad \text{subject to}
\quad \sum\_{R_i = 1} f_i = 1, \quad \sum\_{R_i = 1} f_i (x_i - \mu) =
0, \quad \sum\_{R_i = 1} f_i p_i = W . \\

Write \\N f_i = k_i / p_i\\. Then \\W = \sum\_{R_i = 1} k_i / N\\, the
\\p_i\\ cancel in the likelihood, and its logarithm is, up to a
constant,

\\ \sum\_{R_i = 1} \log k_i + n_0 \log\Bigl(1 - \sum\_{R_i = 1} k_i /
N\Bigr) \quad \text{subject to} \quad \sum\_{R_i = 1} \frac{k_i}{p_i}
c_i = T . \\

So the weights are \\k_i / p_i\\: the inverse response probabilities,
corrected by factors \\k_i \> 0\\ so that they reproduce all totals. The
response model enters only through this constraint, and the likelihood
is largest if all \\k_i = 1\\.

This is also the ordinary empirical likelihood of the \\n\\ sampled
units for the moments \\R_i c_i / p_i - T / n\\, in which all
nonrespondents have the same factor.

## Solution

With \\a_i = d_i / p_i\\ and multipliers \\\lambda\\ the factors are

\\ k_i = \frac{1}{1 + a_i \lambda'c_i - \lambda'T / n}, \\

and \\\beta\\ minimizes the profile

\\ P(\beta) = \max\_\lambda \Bigl\\ \sum\_{R_i = 1} \log(1 + a_i
\lambda'c_i - \lambda'T / n) + n_0 \log(1 - \lambda'T / n) \Bigr\\ . \\

For \\d_i = 1\\ the weight \\a_i k_i\\ equals \\1 / \\(1 - \lambda_1)
p_i + \lambda'c_i\\\\, the form (5) of Qin, Leung and Shao with
\\\lambda_W = (N / n_R)(1 - \lambda_1)\\.

The maximum over \\\lambda\\ is a concave problem with a damped Newton
method. \\\beta\\ is found by Newton’s method with exact derivatives of
\\P\\. The first start is \\\beta = 0\\ except for the intercept, that
is, response at random. The variables are scaled internally, so the
units do not matter.

The estimate is the weighted mean

\\ \hat\mu_y = \frac{\sum\_{R_i = 1} a_i k_i y_i}{\sum\_{R_i = 1} a_i
k_i} . \\

### Number of auxiliary variables

- **Fewer totals than coefficients:** \\\beta\\ is not identified.
  Infinitely many response models reproduce the totals. The engine
  returns `NA` with a warning.
- **As many:** all \\k_i = 1\\, and \\\beta\\ solves \\\sum\_{R_i = 1}
  a_i c_i = T\\. This is calibration weighting,
  [`calib_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/calib_engine.md).
- **More:** the extra totals make \\\beta\\ more precise. They also give
  a test of the response model (`fit$diagnostics$test`): \\2
  P(\hat\beta)\\ is approximately \\\chi^2\\ for a random sample with
  known means. For other cases the engine uses a test based on the
  variance of the totals.

Counted here are linearly independent columns of \\c_i\\, the constant
included.

### Several solutions

\\P\\ can have several local minima, and with as many totals as
coefficients the equations can have several solutions. This happens
mostly with a skewed outcome: a strong effect of \\y\\ can then put a
large part of the weight on a few units. The engine uses the solution
found from response at random and gives a warning. In simulations it was
nearer to the truth than the solution with the highest likelihood. All
solutions found are in `fit$diagnostics$roots`.

## Survey designs

Qin, Leung and Shao assume a simple random sample. With design weights
\\a_i = d_i / p_i\\, and the moments \\R_i a_i c_i - T / n\\ are used
with \\n = N n_R / \sum\_{R_i = 1} d_i\\. If all weights are equal, the
estimates are those of a simple random sample. The extension follows the
idea of the pseudo empirical likelihood of Chen and Sitter (1999) and Wu
(2005), but is not the estimator of either paper. The choice of the
likelihood affects the precision only, and only if there are more totals
than coefficients. The estimator is consistent for each choice, because
the weights \\a_i\\ reproduce the totals in expectation.

**Strata.** With `strata_augmentation = TRUE` the indicators of the
strata are added to \\x_i\\, and their means are the shares of the
strata in the sum of the design weights (Wu, 2005).

**Scale of the weights.** By default \\N = \sum d_i\\. If the weights
are rescaled, give `n_total` on the same scale.

## Standard errors

`variance_method = "linearization"` treats \\\hat\beta\\ as the solution
of

\\ M' V^{-1} \Bigl( \sum\_{R_i = 1} a_i c_i - T \Bigr) = 0, \qquad V =
\sum\_{R_i = 1} a_i^2 c_i c_i' - \frac{1}{n} b b', \qquad b = \sum\_{R_i
= 1} a_i c_i, \\

where \\M\\ is the derivative of the totals with respect to \\\beta\\.
To first order this is the empirical likelihood estimator. The factors
\\k_i\\ replace \\e_i = y_i - \hat\mu_y\\ by its residual from the
regression on \\c_i\\ with the covariances of the same moments. The
variance of the resulting sum over units includes

- the estimation of \\\beta\\,
- the estimation of \\\mu\\, if it is the mean of the sample,
- the sampling design (strata, clusters, finite population corrections
  or replicate weights), if there is one.

For data frames the variance refers to the population from which the
sample is drawn. With many auxiliary variables and few respondents the
standard error is too small.

`variance_method = "bootstrap"` repeats the estimation for resampled
rows, or for replicate weights from
[`svrep::as_bootstrap_design()`](https://bschneidr.github.io/svrep/reference/as_bootstrap_design.html)
with survey designs. It is needed if weights are trimmed. Replicates
start at response at random and are not searched for further solutions.

Confidence intervals use the normal distribution, and for survey designs
the \\t\\ distribution with
[`survey::degf()`](https://rdrr.io/pkg/survey/man/svychisq.html) degrees
of freedom.

## Trimming

`trim_cap` limits the weights on the scale where they sum to
\\\sum\_{R_i = 1} d_i\\. The excess is spread over the other
respondents, so the sum stays the same, but the auxiliary means are no
longer reproduced exactly.

## Diagnostics

`fit$diagnostics` has among others

- `max_equation_residual`: largest relative error of the reproduced
  totals,
- `constraint_sum_aux`: weighted mean of \\x_i - \mu\\, should be 0,
- `weight_max_share`, `weight_top5_share`, `weight_ess`: concentration
  of the weights,
- `auxiliary_inconsistency_max_z`: distance of \\\mu\\ from the
  respondents’ mean in standard deviations. Above 8 the engine warns
  (`options(nmar.el_aux_z_threshold = )`),
- `roots`: all solutions, if there are several,
- `test`: test of the extra totals.

## Code

| File | Content |
|----|----|
| `R/engines_el_engine.R` | [`el_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/el_engine.md) |
| `R/engines_el_impl_input.R`, `R/engines_el_impl_auxiliaries.R` | formula, model matrices, auxiliary means, strata |
| `R/engines_el_impl_core.R` | calibration variables, checks, trimming, bootstrap |
| `R/method_el.R` | several starts, standard errors, ratio test |
| `R/core_el.R` | \\\lambda\\, \\P(\beta)\\ and its derivatives |

## References

- Qin, J., Leung, D., and Shao, J. (2002). Estimation with survey data
  under nonignorable nonresponse or informative sampling. Journal of the
  American Statistical Association, 97(457), 193-200.
  <doi:10.1198/016214502753479338>
- Chen, J., and Sitter, R. R. (1999). A pseudo empirical likelihood
  approach to the effective use of auxiliary information in complex
  surveys. Statistica Sinica, 9, 385-406.
- Wu, C. (2005). Algorithms and R codes for the pseudo empirical
  likelihood method in survey sampling. Survey Methodology, 31(2),
  239-243.
