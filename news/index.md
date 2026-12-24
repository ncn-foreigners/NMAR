# Changelog

## NMAR 0.3.0

- The repository has the standard layout of an R package: sources are in
  `R/`, and `man/`, `NAMESPACE` and `README.md` are committed. The
  package can be installed from GitHub without a build script. Results
  are the same as in 0.2.0.
- Formulas are displayed on the help pages of the website.
- [`coef()`](https://rdrr.io/r/stats/coef.html) and
  [`confint()`](https://rdrr.io/r/stats/confint.html) of
  [`summary()`](https://rdrr.io/r/base/summary.html) return the
  response-model coefficients for
  [`exptilt_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/exptilt_engine.md).
  They returned `NULL`.
- `el_engine(start = )` accepts coefficients without `(Intercept)`,
  which then starts at 0, and asks for names if there are none. Both
  stopped with “subscript out of bounds”.
- Clear errors for a formula without an outcome and for `bootstrap_reps`
  that is infinite or has several values.

## NMAR 0.2.0

### New

- Add induced logistic regression estimator via
  [`induced_logit_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/induced_logit_engine.md),
  implementing the induced-logit approach of Li, Qin and Liu (2023) for
  NMAR outcomes (with a weight-based extension for
  `survey::survey.design` objects).

### Results that change

Parametric tilting
([`exptilt_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/exptilt_engine.md)):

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

- [`exptilt_nonparam_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/exptilt_nonparam_engine.md):
  rows of the same cell share its nonrespondents. Before, each row
  received all of them.
- [`exptilt_nonparam_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/exptilt_nonparam_engine.md):
  response covariates with more than two categories are accepted, and so
  is a formula without an instrument. Both stopped with an error.
- [`exptilt_nonparam_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/exptilt_nonparam_engine.md):
  cells with nonrespondents but no respondents are an error. Their
  nonrespondents were lost.
- [`el_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/el_engine.md):
  bootstrap replicates respect `strata_augmentation` and add stratum
  shares once.
- [`el_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/el_engine.md):
  a stratum may stand in the formula and in the design; the result was
  `NA`.
- [`el_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/el_engine.md):
  with respondents-only survey data, stratum shares are no longer added,
  with a warning. They were computed from respondents and biased the
  estimate. Known shares can be given in `auxiliary_means`.
- [`el_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/el_engine.md):
  stratum shares added to `auxiliary_means` refer to the sum of the
  weights, not to `n_total`.
- [`induced_logit_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/induced_logit_engine.md):
  standard errors of the response coefficients include the estimation of
  the outcome regression. They were 9-17% too small.

### New warnings and messages

- [`el_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/el_engine.md)
  warns when the response model is not identified, for example
  `y ~ x1 | x1`. The estimate then depends on the starting value.
- [`exptilt_nonparam_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/exptilt_nonparam_engine.md)
  warns when the response model is not identified, for example with an
  instrument of two categories and three outcomes.
- [`exptilt_nonparam_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/exptilt_nonparam_engine.md)
  warns when the EM algorithm did not converge;
  [`print()`](https://rdrr.io/r/base/print.html) shows the true status.
- [`exptilt_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/exptilt_engine.md)
  tells when it uses a subsample (`sample_size`).
- [`induced_logit_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/induced_logit_engine.md)
  warns when the outcome is binary. Its help page states that the errors
  must be independent of the covariates.

### Other fixes

- Tilting accepts transformations, factor levels such as `50+` and
  functions defined inside other functions.
- Tilting results contain `n_total` and `n_respondents`.
- `el_engine(control = list(allowSingular = TRUE))` is accepted.
- The examples of
  [`exptilt_nonparam_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/exptilt_nonparam_engine.md)
  use age as the response covariate and gender as the instrument, as in
  Riddles, Kim and Im (2016). They were reversed.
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

- **Empirical Likelihood (EL):** Added
  [`el_engine()`](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/reference/el_engine.md)
  implementing the estimator of Qin, Leung, and Shao (2002). This method
  uses empirical likelihood weights satisfying response mechanism
  equations and auxiliary moment constraints.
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
