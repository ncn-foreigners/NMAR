# Exponential Tilting Theory

This vignette gives the equations behind
[`method_exptilt()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md).
See the vignette *Exponential Tilting* for examples.

## Model

For unit i let y_i be the outcome, R_i = 1 if it responds, w_i its
sampling weight (1 without weights), and x_i all covariates. The
covariates v_i of the response model are a part of x_i; the others are
the instruments.

**Response model**

P(R = 1 \mid x, y) = p(v, y; \gamma) = F(v^T \gamma_v + \gamma_y y),

with F the inverse of the logit, probit or complementary log-log link.
The instruments do not appear in it.

**Outcome model for respondents.** The density of y given x and R = 1 is
f_1(y \mid x), a generalized linear model that is fitted to the
respondents. This model can be checked with the data.

**Nonrespondents.** Bayes’ theorem gives their density:

f_0(y \mid x) = \frac{O(v, y)\\ f_1(y \mid x)}{E_1\\O(v, Y) \mid x\\},
\qquad O = \frac{1 - p}{p}.

With a logit link O = \exp(-v^T \gamma_v - \gamma_y y). Then f_0 is f_1
multiplied by \exp(-\gamma_y y) and scaled: an exponentially tilted
density. For a normal f_1 with mean \mu(x) and variance \sigma^2, f_0 is
normal with mean \mu(x) - \gamma_y \sigma^2 and the same variance.

f_0 exists only if E_1(O \mid x) is finite. For outcomes with heavy
tails, such as the log-normal distribution, this fails if response falls
with y.

## Two scores for \gamma

The equations below are for the logit link. E_0 and E_1 are expectations
under f_0 and f_1, and u = (v^T, y)^T.

### Riddles, Kim and Im (2016)

If y were known for all units, \gamma would solve \sum_i w_i (R_i - p_i)
u_i = 0. The unknown terms of nonrespondents are replaced by their
expectations:

\sum\_{i: R_i = 1} w_i (1 - p_i) u_i - \sum\_{i: R_i = 0} w_i
E_0\\p(v_i, Y)\\ u(v_i, Y) \mid x_i\\ = 0.

This needs a correct f_1. The expectations are computed by numerical
integration (`expectation = "quadrature"`) or with fractional weights,
see below.

### Morikawa and Kim (2021)

If the response model is correct, E(1 - R / p \mid x, y) = 0, so for any
function g

\sum_i w_i \left(1 - \frac{R_i}{p_i}\right) g(x_i; \gamma) = 0

is an unbiased equation for \gamma. The efficient choice is

g^\*(x; \gamma) = \frac{E_1(O\\ u \mid x)}{E_1(O / p \mid x)}.

For a normal f_1 this has a closed form:

g^\*(x; \gamma) = \frac{1}{1 + r(x)} \begin{pmatrix} v \\ \mu(x) -
\gamma_y \sigma^2 \end{pmatrix}, \qquad r(x) = \exp\left(-v^T \gamma_v -
\gamma_y \mu(x) + \tfrac{3}{2} \gamma_y^2 \sigma^2\right).

The outcome model only enters through g^\*. If it is wrong, the equation
is still unbiased and only precision is lost. This is why this score is
the default for a normal outcome with a logit link.

## Fractional weights over the outcomes of respondents

Riddles, Kim and Im (2016) do not integrate over f_1. Because f_1 is the
density of the respondents, their outcomes y_j can be used as the points
of the integral (`expectation = "fractional"`):

E_0\\q(Y) \mid x_i\\ \approx \frac{\sum_j W\_{ij}\\ q(y_j)}{\sum_j
W\_{ij}}, \qquad W\_{ij} = w_j \frac{f_1(y_j \mid x_i)}{C(y_j)}\\ O(v_i,
y_j), \qquad C(y) = \sum_l w_l f_1(y \mid x_l),

with j and l over the respondents. These sums exist also where E_1(O
\mid x) is infinite, but they then depend on the largest observed
outcomes. The survey weights w enter all equations.

### Large samples: a grid of outcomes

With n_1 respondents and n_0 nonrespondents the sums have n_0 n_1 terms.
If n_0 times the number of distinct outcomes is above one million, and
in bootstrap samples, the sums over respondents are replaced by sums
over the points t_1 \< \dots \< t_G of a grid:

\sum\_{j} w_j\\ q(y_j) \approx \sum\_{g=1}^{G} m_g\\ q(t_g), \qquad m_g
= \sum\_{j} w_j\\ \ell_g(y_j),

where \ell_g(y) are the weights of cubic Lagrange interpolation from the
four points nearest to y. The number of points G does not grow with the
sample size.

- C(t_g) is computed from all respondents. The terms of respondents in
  the equations and the final mean use the observed outcomes, not the
  grid.
- The sums are exact if q is a polynomial of degree 3 or lower.
  Otherwise the error is of order h^4 for a step h. It does not depend
  on n and is not a random error.
- The step is 1/15 of the residual standard deviation of the outcome
  model, usually 100 to 400 points. For skewed outcomes the points are
  denser at small values.
- All outcomes are used if there are fewer distinct outcomes than points
  of the grid.
- Interpolation fails if the density changes much within one step, for a
  nonrespondent about 20 or more residual standard deviations from the
  outcomes of respondents. The method checks this at the solution and
  then uses a finer grid or all outcomes.

The grid is an addition of this package and not part of Riddles, Kim and
Im (2016). `method_exptilt(expectation = "fractional", exact = TRUE)`
always uses all outcomes.

## Mean

Means are divided by the sum of the weights.

- `"riddles"`: respondents keep their values, nonrespondents get E_0(Y
  \mid x_i): \hat\mu = \frac{\sum_i w_i \\R_i y_i + (1 - R_i) E_0(Y \mid
  x_i)\\}{\sum_i w_i}.

- `"morikawa"`: with E^\*(Y \mid x) = E_1(Y O / p \mid x) / E_1(O / p
  \mid x) \hat\mu = \frac{1}{\sum_i w_i} \sum_i w_i
  \left\\\frac{R_i}{p_i} y_i + \left(1 - \frac{R_i}{p_i}\right) E^\*(Y
  \mid x_i)\right\\. For a normal f_1, E^\* = \\\mu - \gamma_y
  \sigma^2 + r (\mu - 2 \gamma_y \sigma^2)\\ / (1 + r).

- `"riddles"` with fractional weights: the weighted mean of respondents,
  as in the paper, \hat\mu = \frac{\sum_i R_i w_i y_i / p_i}{\sum_i R_i
  w_i / p_i}.

[`weights()`](https://rdrr.io/r/stats/weights.html) returns values
proportional to w_i / p_i for the respondents.

## Standard errors

The standard errors are based on the linearization of all equations and
include the estimation of both models. Without weights they refer to a
superpopulation, with weights or a survey design to the finite
population. For a finite population they use f_0 also with `"morikawa"`,
so there they need a correct f_1 although the estimate does not.

With fractional weights, or if `bootstrap_reps` is given, the standard
error comes from a bootstrap: the whole estimation is repeated for
samples of the units, drawn with replacement, or for the bootstrap
replicate weights of a survey design.

## Identification

The data determine \gamma_y through the instruments: they shift the
distribution of y, but not response given y and v. Without an instrument
\gamma_y rests only on the assumed form of f_1 and F, and
[`method_exptilt()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
stops, unless `identification = "model"` is given. With a weak
instrument the equations can have no solution, and the estimate is `NA`.
The help page of
[`method_exptilt()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
shows simulations, and
[`nmar_diagnostics()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md)
measures the strength of the instruments.

## Without an instrument

With `identification = "model"` all covariates can be in the response
model, v = x (Beppu et al., 2026). The two models give the response
probability given the covariates only,

\pi(x) = P(R = 1 \mid x) = \frac{1}{1 + E_1\\O(v, Y) \mid x\\}, \qquad
\text{logit}\\ \pi(x) = v^T \gamma_v - \log E_1\\\exp(-\gamma_y Y) \mid
x\\ \\ \text{(logit link)}.

x and R are known for all units. So \gamma_y is identified if the last
term is not a linear function of v. Its derivative with respect to
\gamma_y is E_0(Y \mid x), which is E_1(Y \mid x) at \gamma_y = 0. For a
normal f_1 with a linear mean the term is linear, and \gamma_y is not
identified. For a Poisson f_1 it is \mu(x) \\\exp(-\gamma_y) - 1\\ and
identifies \gamma_y if \mu(x) is not linear.

**Estimator.** \gamma maximizes \sum_i R_i \log \pi(x_i) + (1 - R_i)
\log\\1 - \pi(x_i)\\ with f_1 fitted to the respondents. The method
computes the maximum over \gamma_v for a grid of values of \gamma_y and
so finds the global one. If the likelihood still grows at the end of the
grid, the estimate is `NA`. The mean is that of `"riddles"`.

**Confidence sets.** For the true \gamma_y, \sum_i \\R_i - \pi(x_i)\\
u(x_i) has mean zero for any function u.
[`nmar_weak_ci()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_weak_ci.md)
solves these equations with u = v for \gamma_v, which works for any
strength of identification, and tests \gamma_y with u = \log
E_1\\\exp(-\gamma_y Y) \mid x\\ / \gamma_y. The set contains the values
of \gamma_y that this test does not reject, and the means that belong to
them.

## References

- Beppu, K., Choi, J., Morikawa, K., and Im, J. (2026). Identifying
  enhanced generalized linear model estimation with nonignorable missing
  outcomes. Journal of the Royal Statistical Society Series A, 189(3),
  1546-1568. <https://doi.org/10.1093/jrsssa/qnaf129>
- Morikawa, K., and Kim, J. K. (2021). Semiparametric optimal estimation
  with nonignorable nonresponse data. The Annals of Statistics, 49(5),
  2991-3014. <https://doi.org/10.1214/21-AOS2070>
- Riddles, M. K., Kim, J. K., and Im, J. (2016). A
  propensity-score-adjustment method for nonignorable nonresponse.
  Journal of Survey Statistics and Methodology, 4(2), 215-245.
  <https://doi.org/10.1093/jssam/smv047>
