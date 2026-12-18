# Train one Cubist + PCA(120) model for a single soil property

Faithful to Safanelli 2025: PCA(120) on SNV-preprocessed spectra,
optional log1p target transform, Cubist with inner-CV committee tuning,
Q-statistic UCL on training residuals, normalised-conformal calibration
for prediction intervals.

## Usage

``` r
train_cubist_pca(
  X,
  y,
  family_id,
  prop,
  out_dir,
  n_components = 120L,
  committees_grid = .CUBIST_COMMITTEE_GRID,
  k_inner = 5L,
  inner_subset_n = 2000L,
  min_n = 50L,
  groups = NULL,
  X_lib = NULL,
  lib_groups = NULL,
  pca_scale = FALSE
)
```

## Arguments

- X:

  Numeric matrix of preprocessed (SNV) spectra

- y:

  Numeric target vector

- family_id:

  Family ID (e.g. "OSSL_VisNIR_Cubist")

- prop:

  Soil property name

- out_dir:

  Directory where the trained model files are written. There is no
  default: pass [`tempdir()`](https://rdrr.io/r/base/tempfile.html) for
  a trial run, or
  [`default_model_dir()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/default_model_dir.md)
  to keep the models where
  [`predict_soil()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_soil.md)
  looks for them.

- n_components:

  PCA components (default 120)

- committees_grid:

  Cubist committee values to tune

- k_inner:

  Inner-CV folds for tuning (default 5)

- inner_subset_n:

  Subsample for tuning (default 2000)

- min_n:

  Minimum samples to attempt training (default 50)

- groups:

  Optional group label per row; rows sharing one stay on the same side
  of the train/test split and of every internal CV fold

- X_lib:

  Optional spectral library for the PCA (every spectrum of the sensor,
  labelled or not, prepared like `X`); the PCA is fitted on it minus the
  held-out samples. `NULL` fits it on the training rows.

- lib_groups:

  Sample group per row of `X_lib`, on the labels of `groups`

- pca_scale:

  Scale each band to unit variance before the PCA

## Value

Invisible TRUE on success, NULL on skip
