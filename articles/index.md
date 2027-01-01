# Articles

### Estimators

Step-by-step tutorials for using estimators in nmar package including
both data.frame and survey design objects

- [Empirical
  Likelihood](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/articles/tutorial_empirical_likelihood.md):

  Estimates of a mean with method = “el”, the empirical likelihood
  estimator of Qin, Leung and Shao (2002): formula, known means, survey
  designs, standard errors and checks.

- [Calibration
  Weighting](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/articles/tutorial_calib.md):

  Estimates of a mean with method = “calib” (Chang and Kott, 2008):
  formula, population totals, more totals than coefficients, survey
  designs and checks of the instrument.

- [Exponential
  Tilting](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/articles/tutorial_exptilt.md):

- [Exponential Tilting for Categorical
  Outcomes](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/articles/tutorial_exptilt_categorical.md):

- [Induced Logistic
  Regression](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/articles/tutorial_induced_logit.md):

  Estimates of a mean with method = “induced_logit”, the estimator of
  Li, Qin and Liu (2023): formula, bootstrap standard errors, weak
  instruments, survey designs and error messages.

- [Selection
  Models](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/articles/tutorial_selection.md):

  Estimates of a mean with method = “selection”: a response model and a
  model of the outcome in the full sample, by calibration, maximum
  likelihood or Heckman’s model, and imputation.

- [Semiparametric Response
  Model](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/articles/tutorial_semiparametric.md):

  Estimates of a mean with method = “semiparametric”: the covariates
  affect response by an unknown function, which is estimated. Formula,
  plot of the function and comparison.

- [Multiple Bias
  Calibration](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/articles/tutorial_multibc.md):

  Estimates of a mean with method_multibc() (Cho, Kim and Qiu, 2025):
  several response models and a validation sample, what the estimate
  rests on, and bootstrap standard errors.

- [Multiply Robust
  Calibration](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/articles/tutorial_multirobust.md):

  Estimates of a mean with method_multirobust() (Han, 2018): pairs of a
  response model and an outcome model, how to choose them, and bootstrap
  standard errors.

### Developer

- [Developing a New NMAR
  Estimator](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/articles/developing_new_nmar_estimator.md):

  How to add an estimator to the package: the function of the method,
  its options, the places where it is registered, the result object and
  the tests.

### Theory

- [Empirical Likelihood Theory for
  NMAR](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/articles/el_empirical_likelihood_theory.md):

  The empirical likelihood estimator of Qin, Leung and Shao (2002) as
  computed by method_el(): likelihood, solution, survey weights and
  standard errors.

- [Exponential Tilting
  Theory](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/articles/exptilt_theory.md):

- [Exponential Tilting for Categorical Outcomes:
  Theory](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/articles/exptilt_categorical_theory.md):

- [Induced Logistic Regression Theory for
  NMAR](https://ncn-foreigners.ue.poznan.pl/NMAR/index.html/articles/induced_logit_theory.md):

  Mathematical details and implementation crosswalk for the induced
  logistic regression estimator for NMAR nonresponse implemented in the
  NMAR package, including the IID estimator in Li-Qin-Liu and the
  package’s survey-design extension.
