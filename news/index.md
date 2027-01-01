# Changelog

## NMAR 0.7.1

Documentation only. The code of the methods did not change.

- The tutorials on empirical likelihood and induced logistic regression
  use the interface of 0.7.0: the method by name, `weights`, and the
  tools for results. Both use the data of the tutorial on exponential
  tilting, so the estimates can be compared.
- Tutorial on induced logistic regression: the first example has a
  strong instrument. In the old one the estimate was 0.42 for a true
  mean of 1.55. These data are now an example of a weak instrument.
- The guide for developers describes the present code, with a complete
  example of a new method.
- Theory of induced logistic regression: standard errors of the response
  coefficients. Theory of empirical likelihood: designs with replicate
  weights are not supported.
- New tutorial on calibration weighting (`method = "calib"`): population
  totals, totals from another survey, more totals than coefficients,
  checks of the instrument.
- New tutorial on selection models (`method = "selection"`): weights or
  predictions, imputed values, also if the covariates of nonrespondents
  are not known, and the model of Heckman.
- New tutorial on the semiparametric response model
  (`method = "semiparametric"`): what the unknown function is, a plot of
  its estimate, and when the method is worth it.
- New tutorial on multiple bias calibration
  ([`method_multibc()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_multibc.md)):
  with several response models the estimate rests mainly on the
  validation sample, and an error of that sample goes into the estimate
  (simulation).
- New tutorial on multiply robust calibration
  ([`method_multirobust()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_multirobust.md)):
  choice of the pairs, and an example in which contradicting pairs make
  the estimate useless although one pair is correct.
- Tutorial on exponential tilting: the example with a binary outcome had
  a wrong response model (bias 0.04, coverage of 95% intervals 46% in
  200 samples). It has new data, in which the model is correct.
- Help page of
  [`method_exptilt()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md):
  how survey weights enter the fractional weights. The paper of Riddles,
  Kim and Im (2016) has none.

## NMAR 0.7.0

New interface. The old names do not work any more. Estimates of the
methods that remain do not change.

- The estimation method is given in `method`, by its name or by its
  function with options:
  `nmar(y ~ x1 + x2 | x2, data, method = "exptilt")` or
  `method = method_exptilt(score = "riddles")`.
- New names: `calib_engine()`, `el_engine()`, `selection_engine()`,
  `semiparametric_engine()`, `induced_logit_engine()` and
  `multirobust_engine()` are now
  [`method_calib()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_calib.md)
  and so on. `tilt_engine()` is
  [`method_exptilt()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md),
  `categorical_engine()` is
  [`method_exptilt_categorical()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt_categorical.md),
  and `mbc_engine()` is
  [`method_multibc()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_multibc.md).
- One function for exponential tilting:
  [`method_exptilt()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
  has the features of `tilt_engine()` and of the older
  `exptilt_engine()`, which was removed.
  - `expectation = "fractional"` computes the expectations of
    nonrespondents over the outcomes of respondents, as Riddles, Kim and
    Im (2016), with a grid of outcomes for large samples; `exact = TRUE`
    uses all outcomes. Estimates and bootstrap standard errors are those
    of `exptilt_engine()` in 0.6.0. There is no `sample_size` any more:
    large samples are computed in blocks, one million rows took 70
    seconds.
  - `bootstrap_reps`: bootstrap standard errors, the default for
    `"fractional"` (50 samples). Otherwise they are analytic.
  - `family = "lognormal"` and `family = "exponential"`, without the
    package distributions3 and also for
    [`method_selection()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md).
- New
  [`nmar_index()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_index.md):
  indices of nonignorable nonresponse that need no instrument, SMUB and
  SMAB of Little, West, Boonstra and Hu (2020) and MUBP of Andridge et
  al. (2019) for binary outcomes. They show the mean for a given
  dependence of response on the outcome. Survey weights, designs, known
  totals and analytic standard errors.
- `method_exptilt(identification = "model")`: no instrument is needed,
  `y ~ x | x` is possible, if the expected outcome of respondents is not
  a linear function of the covariates (Beppu, Choi, Morikawa and Im,
  2026), for example for counts, skewed and binary outcomes. Models that
  are not identified are errors, weak identification gives a warning.
- `nmar_weak_ci(assume = "outcome")`: confidence sets for
  [`method_exptilt()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
  that use both of its models and need neither a total nor an
  instrument. In simulations the test had the right level also if the
  covariates were not related to the outcome.
- [`nmar_weak_ci()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_weak_ci.md)
  reports if the estimate lies outside its confidence set (`test_fit`).
  The set uses only the totals, the estimate of
  [`method_exptilt()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
  and
  [`method_selection()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md)
  also an outcome model; if they disagree, at least one assumption is
  probably wrong. Before, nothing in the result pointed to this.
- `nmar(counts = )`: data with one row for each combination of values
  and the number of units, for all methods. It replaces the wide table
  of `exptilt_nonparam_engine()`, which was removed; its model is
  `method_exptilt_categorical(interactions = TRUE)`.
- The outcome can be written right of `|` to show that response depends
  on it: `y ~ x1 + x2 | y + x2` is the same model as `y ~ x1 + x2 | x2`.
  Leaving it out does not mean response at random.
- [`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
  lists the available methods if `method` is missing or unknown.
- README: which method to choose, which methods weight and which use
  expected values, and how to extract the weights.
- `nleqslv` is not needed any more.
- [`method_exptilt()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
  and
  [`method_selection()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md):
  an outcome model that was solved, but whose deviance still changed by
  rounding errors, was reported as not converged and the result was
  `NA`. This happened for binary outcomes with many equal rows.
- [`method_exptilt()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt.md)
  and
  [`method_selection()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_selection.md)
  with a binary outcome: a unit with an extreme covariate value, and so
  a fitted probability close to 0 or 1, was reported as separation and
  the result was `NA`.
- [`method_exptilt_categorical()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/method_exptilt_categorical.md)
  finds the solution of small tables in which a group has only
  respondents of a category that is estimated to respond always. Before,
  the result was `NA`, for example for the data of Riddles, Kim and Im
  (2016, Appendix 3).

## NMAR 0.6.0

- New engine `semiparametric_engine()`: the log odds of response are
  g(b) + gamma y with an unknown function g of the covariates right of
  `|` (Kim and Yu, 2011; Shao and Wang, 2016; Shetty, Ma and Zhao,
  2025). The other engines assume that they are linear. `b` can have any
  number of categorical and up to two continuous covariates. Analytic
  standard errors, also for survey designs. In simulations with a
  nonlinear g, 95% intervals covered the true mean in 94% to 95% of
  samples, those of `tilt_engine()` with linear effects in 15% to 77%.

## NMAR 0.5.1

`exptilt_engine()`:

- Large samples: the expectations of nonrespondents use a grid of
  outcomes instead of the outcomes of all respondents. A sample of 4000
  households takes 0.1 instead of 3 seconds, and all 32,451 households
  of `hbsurvey` 1 second. The difference to the exact sums is much
  smaller than the standard error, see the help page. `exact = TRUE`
  uses all outcomes. Estimates of small samples do not change (up to one
  million pairs of nonrespondents and distinct outcomes, about 2000
  units); their bootstrap standard errors change by a factor below
  1.000001.
- The default of `sample_size` is 100000 instead of 2000. Before, larger
  data were replaced by a random subsample of 2000 rows. **Estimates for
  data with more than 2000 rows change:** they use all rows now, and
  their standard errors are smaller. `sample_size = 2000` gives a
  subsample as before.
- The default of `bootstrap_reps` is 50 instead of 10. With 10
  replicates the standard error is unstable, and 95% intervals covered
  the true mean in 86% to 89% of simulated samples; with 50 in 91% (1000
  units). In 400 samples of 3000 households from `hbsurvey`, coverage
  was 93.5% with the new defaults.
- Results no longer contain the matrices of the fit. A saved result for
  2000 households has 3 instead of 11 MB.
- Errors for `NA` or more than one value in logical arguments of
  `exptilt_engine()` and `el_engine()`.

## NMAR 0.5.0

Tools for the results of
[`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md).
They work with `calib_engine()`, `el_engine()`, `tilt_engine()` and
`selection_engine()`; the help pages list exceptions.

- [`nmar_diagnostics()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_diagnostics.md):
  strength of the instruments (F statistic), test of extra totals,
  distribution of the weights.

- [`nmar_weak_ci()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_weak_ci.md):
  confidence sets that are valid with weak instruments (Anderson and
  Rubin, 1949). In simulations 95% sets covered the true mean in 94% to
  99% of samples also with an instrument that is not related to the
  outcome; the usual interval in 76%.

- [`nmar_sensitivity()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_sensitivity.md):
  the mean if the instruments affect response directly, from the
  assumption of the engine to response at random.

- [`nmar_bias()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_bias.md):
  difference between the mean under response at random and the mean of
  [`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md),
  with a standard error and a test.

- [`nmar_replicate()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_replicate.md):
  a replicate design of the `survey` package with the final weights, for
  domain means, quantiles, regressions and the mean of `y` if the
  formula has `log(y)`. Standard errors include the estimation of the
  response model.

- [`nmar_gof()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_gof.md),
  [`nmar_select()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_select.md),
  [`nmar_impute()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_impute.md),
  [`nmar_boot()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_boot.md):
  goodness of fit of the outcome model, comparison of response models,
  imputed values for nonrespondents, and a parametric bootstrap. For
  `tilt_engine()` and `selection_engine()`.

- `nmar_impute(covariates = "impute")` imputes the covariates of
  nonrespondents too, if only population totals are known (Pfeffermann
  and Sikov, 2011). For `selection_engine(totals = )`.

- [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) for results of
  `tilt_engine()` and `selection_engine()`.

- New data `hbsurvey`: the 32,451 households with complete data of the
  Polish Household Budget Survey 2005, with labels of the categories
  ([\#79](https://github.com/ncn-foreigners/NMAR/issues/79)). Use them
  as a population: draw samples, generate nonresponse and compare
  estimates with the values of the population.

- `polish_households` was removed. It contained only the respondents of
  a simulated nonresponse on the same survey, 19,330 households with too
  low expenditure. Use `hbsurvey`; the old variables are
  `y_exp = expenditure / mean(expenditure)` and
  `resp = plogis(1 - 0.6 * y_exp)`.

Changes in the engines:

- `calib_engine(totals = )` and `selection_engine(totals = )`: totals
  can come from another survey, as its design, as the result of
  [`survey::svytotal()`](https://rdrr.io/pkg/survey/man/surveysummary.html)
  or from
  [`nmar_totals()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_totals.md).
  Standard errors include the sampling error of these totals.
- `el_engine(auxiliary_means = )`: means can come from another survey,
  as the result of
  [`survey::svymean()`](https://rdrr.io/pkg/survey/man/surveysummary.html)
  or from
  [`nmar_totals()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_totals.md),
  with the same effect on the standard error. In 1000 simulated samples
  95% intervals covered the true mean in 94% of samples; with the means
  taken as known in 72%.
- `el_engine(family = "cloglog")`: complementary log-log link, as in the
  other engines.
- Shorter computing time of `exptilt_engine()`, `tilt_engine()`,
  `selection_engine(estimator = "likelihood")`, `el_engine()`,
  [`nmar_select()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_select.md),
  [`nmar_sensitivity()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_sensitivity.md)
  and
  [`nmar_weak_ci()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_weak_ci.md),
  with the same results.
- `tilt_engine()`, `selection_engine()` and `categorical_engine()`
  accept splines, polynomials and combined factors of a response
  covariate left of `|`, for example `y ~ splines::ns(x1, 4) + x2 | x1`.
  They stopped with “Linearly dependent terms in the outcome model”,
  because `x1` is a combination of the columns of `ns(x1, 4)`.
- Interactions: R can name the same term `x1:x2` left of `|` and `x2:x1`
  right of it, also for `y ~ x1 + z | x2 + x1:x2`.
  `selection_engine("calibration")` and `nmar_bias(adjust = "response")`
  then stopped, and results listed the term as an instrument. `totals`
  and `auxiliary_means` can use either name.
- Names with a space in `induced_logit_engine()`, such as `my x`: with a
  survey design the mean was `NA`. With a data frame and
  `standardize = TRUE` the mean was correct, but the coefficient of such
  a covariate in the response model was not on the original scale, with
  a warning about the scaling recipe.
- `exptilt_engine(sample_size = )`: printed results,
  [`summary()`](https://rdrr.io/r/base/summary.html) and `glance()`
  combined the number of all units with the respondents of the
  subsample, for example “Sample size: 900 (respondents: 204)”. They
  show the subsample now: “Sample size: 300 of 900 (respondents: 204)”.
  The messages of `trace_level` had the wrong size of the subsample and
  exchanged the percentages of respondents and nonrespondents.
- Help page of `exptilt_engine()`: `y_dens = "auto"` was listed, but the
  engine never accepted it.
- `exptilt_nonparam_engine()`: the default of `max_iter` is 20000
  instead of 100. With 100 iterations the EM algorithm converged in 2 of
  400 simulated samples (Simulation II of Riddles, Kim and Im, 2016),
  and shares were off by 0.03 on average, with a warning.
- `categorical_engine()`: the solver tries more steps before it reports
  that there is no solution. With weak instruments it returned `NA` in
  13 of 400 simulated samples that have a solution. Other results do not
  change.
- The help page of `tilt_engine()` explains when a categorical covariate
  or a nonlinear term, such as an interaction, is enough to identify the
  model, with simulations.
- `tilt_engine(family = )` and `selection_engine(family = )`:
  [`nmar_family()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar_family.md)
  makes a family from a distribution of the package `distributions3`,
  for example the negative binomial.

## NMAR 0.4.2

- [`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
  has the argument `weights` for the sampling weights of a data frame:
  `nmar(y ~ x1 | x2, data, calib_engine(), weights = w)`. The result is
  the same as with
  `data = survey::svydesign(ids = ~1, weights = ~w, data = data)`.
  `mbc_engine()` and `multirobust_engine()` do not support weights.
- `polish_households`: the help page describes the variables, the source
  and which households the data contain. It named the package `RClas` as
  the source, which was wrong.
- `exptilt_engine()` and `exptilt_nonparam_engine()`: messages about
  unusable data name the variables, for example “Missing values in: x1.”
  instead of “Validation Error (4): X contains NA values.”
- Slow tests are skipped on CRAN.

## NMAR 0.4.1

Fixes from a review of 0.4.0 with unusual data and arguments. Other
results change only in the cases listed here.

### Results that change

- `exptilt_engine()`: with an outcome or a covariate far from zero the
  solver could stop at a wrong estimate without a warning. For `y + 1e5`
  the estimate was off by 0.26 (median of 120 samples) and up to 0.96.
  The equations are now solved for centred variables.
- `exptilt_engine()`: the solver could run to a solution with extreme
  coefficients, mostly with few respondents. In 48 simulated samples of
  600 units with 8% response the root mean square error was 1.26; with
  shorter steps it is 0.31. With 34% to 76% response it happened in 1 of
  480 fits: the share of a 0/1 outcome was 1.00, now 0.56 (0.50 in the
  full sample).
- `categorical_engine()`:
  [`confint()`](https://rdrr.io/r/stats/confint.html) and `tidy()`
  compute the intervals of shares on the logit scale, so they stay
  between 0 and 1. In simulations their width and coverage are the same
  as before.
- `calib_engine()`, `tilt_engine()`, `selection_engine()` and
  `categorical_engine()` refuse formulas without an intercept, for
  example `y ~ x1 - 1 | x2`. They added it without a message.
- All engines refuse designs with negative weights. The new engines left
  these units out without a message.
- All engines refuse an outcome that is a date or a time difference, and
  `exptilt_engine()` also a factor or text, which it used as codes.
- `control = list(tol = )` above `1e-8` is reduced to it with a warning.
  With `tol = 1` the starting values were reported as the solution.

### Warnings and messages

- `exptilt_engine()` warns if there is no instrument, if one respondent
  has a large share of the total weight, and if the errors of the
  outcome model are so small that most nonrespondents have fewer than
  three respondents with an outcome that the model allows.
- `induced_logit_engine()` gives a warning with the reason if it has no
  estimate. It returned `NA`, and only
  [`print()`](https://rdrr.io/r/base/print.html) showed why.
- `nmar(trace_level = )` prints the steps of the engines added in 0.4.0.
- Clear errors for data without nonrespondents, options that are not
  `TRUE` or `FALSE`, totals and auxiliary means that are not finite, a
  wrong confidence level, `bootstrap_reps` that is not a whole number, a
  wrong `start` in `el_engine()`, variables missing in the validation
  sample of `mbc_engine()`, and an engine without parentheses, such as
  `nmar(f, d, calib_engine)`.
- Warnings of `selection_engine()` name the means (“weighted mean”,
  “mean with imputed values”) instead of Y1, Y2 and Y3.

### Other changes

- The help pages of `tilt_engine()`, `categorical_engine()` and
  [`weights()`](https://rdrr.io/r/stats/weights.html) say which means
  the weights reproduce.
- R 4.0.0 or later is required. The code already used functions of this
  version.

## NMAR 0.4.0

New engines. Their standard errors are analytic and include the
estimation of the response model, except for `mbc_engine()` and
`multirobust_engine()`, which use a bootstrap. These two do not support
survey designs. The formula is `y ~ a | b` with the response covariates
`b`. For these two it is `y ~ a`, and the models are given in lists.

- `calib_engine()`: calibration weighting (Chang and Kott, 2008; Kott
  and Liao, 2017). Needs no model for the outcome.
- `tilt_engine()`: exponential tilting with the score of Morikawa and
  Kim (2021) or of Riddles, Kim and Im (2016). For a normal outcome with
  a logit link the first is the default, because its estimates stay
  consistent if the outcome model is wrong. The help page compares both.
- `selection_engine()`: selection models by calibration (Pfeffermann and
  Sikov, 2011), by maximum likelihood, or of Heckman (1979). The mean is
  weighted; `imputation = TRUE` imputes the values of nonrespondents and
  is the default for Heckman’s model.
- `mbc_engine()`: multiple bias calibration (Cho, Kim and Qiu, 2025)
  with several response models and a validation sample:
  `mbc_engine(response = list(~ y + x1, ~ y + x2), validation = v)`.
- `multirobust_engine()`: multiply robust calibration (Han, 2018) to
  several pairs of a response model and a model of the outcome among
  respondents. One pair in which both models are correct is enough.
  Pairs are made with
  [`model_pair()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/model_pair.md):
  `multirobust_engine(pairs = list(model_pair(response = ~ y + x2, outcome = ~ x1 + x2), model_pair(response = ~ y + x1, outcome = ~ x1)))`.
  A pair can have its own link and family.
- `categorical_engine()`: shares of an outcome with two or more
  categories (Riddles, Kim and Im, 2016). With `interactions = TRUE` and
  covariates that form cells it gives the estimates of
  `exptilt_nonparam_engine()`, but solves the equations directly and has
  standard errors. `y_hat` and `se` have one element per category. At a
  boundary solution (response probability 1 for a category) the shares
  are given without standard errors.

Means of the new engines are divided by the sum of the weights. If the
population size is given in `totals`,
[`print()`](https://rdrr.io/r/base/print.html) shows both.

### `el_engine()`

The estimator is computed by new code. For data frames, and for designs
with equal weights or with as many auxiliary variables as needed, the
estimates are the same as in 0.3.0.

- Standard errors are analytic by default
  (`variance_method = "linearization"`) and include the estimation of
  the response model and of auxiliary means. Until now the default was
  `"bootstrap"`, which stays available and is needed for trimmed
  weights. `vcov` of the response coefficients is available, so
  [`summary()`](https://rdrr.io/r/base/summary.html) shows their
  standard errors.
- **Results that change:** designs with unequal weights and more
  auxiliary variables than needed. In 60 simulated stratified samples of
  600 units the estimate changed by 0.0006 on average and by 0.002 at
  most; its standard deviation was 0.07.
- **Results that change:** if the response model is not identified, for
  example `y ~ x1 | x1`, the estimate is `NA` with a warning. Before, it
  was a number that depended on the starting value.
- **Results that change:** designs with several stages, such as
  `ids = ~psu + ssu`. Every first-stage cluster was taken for a stratum
  and got its own constraint; in a simulation with 100 clusters the bias
  was half a standard deviation and 95% intervals covered in 90.5%. Now
  only strata of the first stage are used. Designs with one stage are
  not affected.
- If the equations have several solutions, a warning is given and
  `diagnostics$roots` has all of them.
- With more auxiliary variables than needed `diagnostics$test` tests the
  response model.
- `control` has `maxit` and `tol`. The parameters of `nleqslv` are
  ignored with a warning. `standardize` has no effect any more: results
  do not depend on the units. `start` uses `beta` only.
- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) have the same
  layout as for the other new engines. `diagnostics` and `glance()` no
  longer contain quantities of the old solver, such as
  `jacobian_condition_number`.

### Other changes

- A [`survey::twophase()`](https://rdrr.io/pkg/survey/man/twophase.html)
  design is refused with a clear message by all engines. It stopped with
  “argument is of length zero”.

## NMAR 0.3.0

- The repository has the standard layout of an R package: sources are in
  `R/`, and `man/`, `NAMESPACE` and `README.md` are committed. The
  package can be installed from GitHub without a build script. Results
  are the same as in 0.2.0.
- Formulas are displayed on the help pages of the website.
- [`coef()`](https://rdrr.io/r/stats/coef.html) and
  [`confint()`](https://rdrr.io/r/stats/confint.html) of
  [`summary()`](https://rdrr.io/r/base/summary.html) return the
  response-model coefficients for `exptilt_engine()`. They returned
  `NULL`.
- `el_engine(start = )` accepts coefficients without `(Intercept)`,
  which then starts at 0, and asks for names if there are none. Both
  stopped with “subscript out of bounds”.
- Clear errors for a formula without an outcome and for `bootstrap_reps`
  that is infinite or has several values.

## NMAR 0.2.0

### New

- Add induced logistic regression estimator via
  `induced_logit_engine()`, implementing the induced-logit approach of
  Li, Qin and Liu (2023) for NMAR outcomes (with a weight-based
  extension for `survey::survey.design` objects).

### Results that change

Parametric tilting (`exptilt_engine()`):

- Response covariates (right of `|`) now also enter the outcome density.
  Without them the estimate was biased whenever the outcome depended on
  them. A covariate may stand in both blocks.
- Survey weights enter the outcome density. They were ignored, which
  gave biased estimates when weights were related to the outcome.
- The exponential density used the linear predictor in place of the
  mean.
- The solver starts at zero and uses the score divided by the sum of
  weights, so results no longer depend on the seed, the scale of the
  weights or units. The default of `stopping_threshold` is `1e-6`;
  values above `1e-4` are reduced with a warning.
- `standardize = TRUE` no longer rescales the outcome.
- A fit that did not converge gives a warning and `NA`, or an error with
  `on_failure = "error"`. Before, it was reported as converged.
- [`weights()`](https://rdrr.io/r/stats/weights.html) returns the design
  weight divided by the response probability, for respondents, instead
  of the design weights.

Other engines:

- `exptilt_nonparam_engine()`: rows of the same cell share its
  nonrespondents. Before, each row received all of them.
- `exptilt_nonparam_engine()`: response covariates with more than two
  categories are accepted, and so is a formula without an instrument.
  Both stopped with an error.
- `exptilt_nonparam_engine()`: cells with nonrespondents but no
  respondents are an error. Their nonrespondents were lost.
- `el_engine()`: bootstrap replicates respect `strata_augmentation` and
  add stratum shares once.
- `el_engine()`: a stratum may stand in the formula and in the design;
  the result was `NA`.
- `el_engine()`: with respondents-only survey data, stratum shares are
  no longer added, with a warning. They were computed from respondents
  and biased the estimate. Known shares can be given in
  `auxiliary_means`.
- `el_engine()`: stratum shares added to `auxiliary_means` refer to the
  sum of the weights, not to `n_total`.
- `induced_logit_engine()`: standard errors of the response coefficients
  include the estimation of the outcome regression. They were 9-17% too
  small.

### New warnings and messages

- `el_engine()` warns when the response model is not identified, for
  example `y ~ x1 | x1`. The estimate then depends on the starting
  value.
- `exptilt_nonparam_engine()` warns when the response model is not
  identified, for example with an instrument of two categories and three
  outcomes.
- `exptilt_nonparam_engine()` warns when the EM algorithm did not
  converge; [`print()`](https://rdrr.io/r/base/print.html) shows the
  true status.
- `exptilt_engine()` tells when it uses a subsample (`sample_size`).
- `induced_logit_engine()` warns when the outcome is binary. Its help
  page states that the errors must be independent of the covariates.

### Other fixes

- Tilting accepts transformations, factor levels such as `50+` and
  functions defined inside other functions.
- Tilting results contain `n_total` and `n_respondents`.
- `el_engine(control = list(allowSingular = TRUE))` is accepted.
- The examples of `exptilt_nonparam_engine()` use age as the response
  covariate and gender as the instrument, as in Riddles, Kim and Im
  (2016). They were reversed.
- The tilting tutorial described the block right of `|` as the
  instrument. It holds the response covariates.
- The induced-logit example in the README was not identified and
  returned `NA`.

## NMAR 0.1.2

CRAN release: 2026-02-05

- Bootstrap replicate evaluation backend is now configurable via
  `options(nmar.bootstrap_apply = "auto"|"base"|"future")`. Default
  bootstrap behavior (`nmar.bootstrap_apply = "auto"`) uses
  [`base::lapply()`](https://rdrr.io/r/base/lapply.html) unless the
  current future plan has more than one worker; if so, it uses
  `future.apply::future_lapply(future.seed = TRUE)` when available.
- Exptilt validation now rejects non-finite values (e.g., `Inf`, `-Inf`)
  in covariates (and non-finite observed outcomes).

## NMAR 0.1.1

CRAN release: 2026-01-16

- CRAN release-related fixes
- Fix `return` roxygen keyword in S3 Functions
- Add research doi references to DESCRIPTION file

## NMAR 0.1.0

### Initial CRAN Release

- First release of the **NMAR** package for estimating nonignorable
  nonresponse (NMAR) bias in survey data.

### Methods

- **Empirical Likelihood (EL):** Added `el_engine()` implementing the
  estimator of Qin, Leung, and Shao (2002). This method uses empirical
  likelihood weights satisfying response mechanism equations and
  auxiliary moment constraints.
- **Exponential Tilting (Parametric & Nonparametric):** Included robust
  implementations for both microdata (`exptilt_engine`) and aggregated
  contingency tables (`exptilt_nonparam_engine`) based on Riddles, Kim,
  and Im (2016).

### Key Features

- **Unified API:** All estimators are accessible via a single,
  consistent
  [`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
  interface supporting standard formula syntax (e.g., `Y ~ X | Z`).
- **Complex Survey Support:** Seamless integration with the `survey`
  package.
  [`nmar()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/nmar.md)
  accepts `survey.design` objects, automatically handling weights and
  stratification.
- **Variance Estimation:** Robust bootstrapping (S3) implementation for
  standard errors and confidence intervals across all engines.
- **Diagnostics:** Rich return objects including convergence statistics,
  Jacobian condition numbers, and detailed weight summaries.

### Major Changes

- **Refactored Architecture:** The `exptilt` and `el` engines share a
  unified structural design, ensuring consistent behavior for controls,
  standardization, and error handling.
- **Standardization:** Added `standardize = TRUE` argument to engines to
  improve numerical stability during optimization.
