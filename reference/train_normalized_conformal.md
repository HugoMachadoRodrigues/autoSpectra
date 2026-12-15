# Train a normalised-conformal calibration for a Cubist + PCA model

Follows the Safanelli 2025 procedure (eqs. 9-10), with the calibration
split that makes it a proper split-conformal method:

1.  Cross-validated predictions \\\hat{y}\_i^{CV}\\ on (a subsample of)
    the training set via internal k-fold CV

2.  Absolute residuals \\\delta_i = \|y_i - \hat{y}\_i^{CV}\|\\

3.  An error model (Cubist on the same PC scores) learns \\\delta\\

4.  Non-conformity scores \\\alpha_i = \|y_i - \hat{y}\_i\| /
    \hat{\delta}\_i\\ are computed on a held-out calibration set
    (`X_cal`, `y_cal`) predicted by the final response model. Without
    one, the CV residuals are halved: the error model is fitted on one
    half and the scores come from the other.

5.  The finite-sample-corrected quantile of \\\alpha\\ is stored for
    every level in `levels`

## Usage

``` r
train_normalized_conformal(
  pca,
  response_model,
  X_train,
  y_train,
  confidence = 0.68,
  committees = NULL,
  k_cv = 5L,
  conformal_subset_n = 10000L,
  seed = 42L,
  groups = NULL,
  levels = .CONFORMAL_LEVELS,
  X_cal = NULL,
  y_cal = NULL
)
```

## Arguments

- pca:

  Fitted PCA list (from
  [`.fit_pca()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/dot-fit_pca.md))

- response_model:

  Cubist model trained on `pca$scores`

- X_train:

  Preprocessed TRAINING spectra used to fit `response_model`

- y_train:

  Numeric vector of training targets

- confidence:

  Default confidence level (0.68 = ~1 SD per Safanelli)

- committees:

  Cubist committees for the error model (default = same as response
  model when retrievable, else 5)

- k_cv:

  Folds used to obtain CV residuals on the training set (default 5)

- conformal_subset_n:

  Cap on how many training samples feed the inner CV that produces the
  residuals (default 10000). Calibration only needs a stable quantile,
  so a subsample avoids refitting the full training set k_cv times.

- seed:

  RNG seed

- groups:

  Optional group labels for the training rows; members of a group stay
  in the same CV fold and the same calibration half

- levels:

  Confidence levels for which the quantile is stored

- X_cal, y_cal:

  Optional held-out calibration spectra and targets, never used to fit
  `response_model`. Recommended: CV residuals come from weaker models
  than the final one and make intervals over-cover.

## Value

List with `error_model`, `alpha_q` (at `confidence`), `confidence`,
`levels` and `alpha_grid`
