# Exponential Tilting for Categorical Outcomes: Theory

This vignette gives the equations behind
[`method_exptilt_categorical()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt_categorical.md).
They follow Riddles, Kim and Im (2016). See the vignette *Exponential
Tilting for Categorical Outcomes* for examples.

## Model

The outcome y has the categories 1, \dots, K. The covariates are x = (v,
z): v stands in the response model, and z are the instruments.

- **Response**: p_k(v) = P(R = 1 \mid y = k, v) = F(u_k(v)^T \gamma),
  where u_k(v) contains indicators of the categories and v, with
  `interactions = TRUE` also their products. The odds of nonresponse are
  O_k(v) = \\1 - p_k(v)\\ / p_k(v).
- **Respondents**: f\_{1k}(x) = P(y = k \mid x, R = 1). With `"cells"`
  these are the respondents’ shares in every combination of the
  covariates, with `"logit"` a multinomial logit model.
- **Nonrespondents**, by Bayes’ theorem:

f\_{0k}(x) = \frac{f\_{1k}(x)\\ O_k(v)}{\sum_l f\_{1l}(x)\\ O_l(v)}.

## Equations

\gamma solves the mean-score equations. With s\_{1k} and s\_{0k} the
derivatives of \log p_k and \log(1 - p_k) with respect to \gamma, and
w_i the sampling weights,

\sum\_{i: R_i = 1} w_i\\ s\_{1 y_i}(v_i) + \sum\_{i: R_i = 0} w_i \sum_k
f\_{0k}(x_i)\\ s\_{0k}(v_i) = 0.

The data enter only through sums over units with the same covariates.
This is why the computation is fast for tables, however large the counts
are.

The share of category k uses the expected categories of nonrespondents:

\hat\theta_k = \frac{\sum\_{i: R_i = 1} w_i I(y_i = k) + \sum\_{i: R_i =
0} w_i f\_{0k}(x_i)}{\sum_i w_i}.

[`weights()`](https://rdrr.io/r/stats/weights.html) returns values
proportional to w_i / p\_{y_i}(v_i) for the respondents.

## Fully nonparametric approach

With `"cells"` and `interactions = TRUE` every pair (v, k) has its own
odds O_k(v). Let N\_{k v z} be the weighted number of respondents of
category k in the cell (v, z) and M\_{v z} that of nonrespondents.
Riddles, Kim and Im (2016, Appendix 2) use an EM algorithm. It repeats

M\_{k v z} = M\_{v z} \frac{N\_{k v z}\\ O_k(v)}{\sum_l N\_{l v z}\\
O_l(v)}, \qquad O_k(v) = \frac{\sum_z M\_{k v z}}{\sum_z N\_{k v z}}.

A fixed point with positive odds solves the mean-score equations. It
maximizes

\sum\_{v, z} \Big\\ M\_{v z} \log \sum_k N\_{k v z} O_k(v) - \sum_k
N\_{k v z} O_k(v) \Big\\,

which is concave in the odds. EM can need thousands of steps. The
package solves the equations directly, which also gives standard errors.

At the solution the expected numbers of nonrespondents and the weights
agree, \sum_z N\_{k v z} O_k(v) = \sum_z M\_{k v z}. So here the
weighted shares equal the shares above. In the model without
interactions they differ slightly.

## Boundary solutions

The maximum can have O_k(v) = 0: all units of category k respond, and
the coefficient is infinite. The shares are then reported with a warning
and without standard errors.

## Identification

In the fully nonparametric approach there are K unknown odds for every
v. The function above determines them only if, for every v, the numbers
N\_{k v z} form a matrix (rows z, columns k) of rank K. So the
instruments need at least K categories, and the distributions of y among
respondents must differ enough between them. If z has exactly K
categories, a solution with positive odds satisfies M\_{v z} = \sum_k
N\_{k v z} O_k(v) in every cell.

Without interactions there are fewer parameters, and fewer categories of
the instruments can be enough.

## Reference

Riddles, M. K., Kim, J. K., and Im, J. (2016). A
propensity-score-adjustment method for nonignorable nonresponse. Journal
of Survey Statistics and Methodology, 4(2), 215-245.
<https://doi.org/10.1093/jssam/smv047>
