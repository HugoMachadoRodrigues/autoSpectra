# Perform 10-fold CV with refitting for one (family, property) combination

Dispatches to either VAE or Cubist+PCA training on each fold based on
the family's algorithm.

## Usage

``` r
cv_train_property(
  X,
  y,
  family_id,
  prop,
  folds,
  fam,
  mask = NULL,
  groups = NULL,
  X_lib = NULL,
  lib_groups = NULL,
  lib_datasets = NULL,
  datasets = NULL,
  pca_scale = FALSE,
  ...
)
```

## Arguments

- X:

  Numeric matrix of model-ready spectra (Cubist), or for masked-VAE
  families the resampled, unpreprocessed spectra with uncovered bands
  `NA` (see
  [`train_maskedVAE()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_maskedVAE.md))

- y:

  Numeric target vector

- family_id:

  Family identifier

- prop:

  Soil property name

- folds:

  List of integer test-index vectors (from
  [`random_kfold()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/random_kfold.md)
  or
  [`stratified_kfold()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/stratified_kfold.md))

- fam:

  Family list from `model_registry`

- mask:

  Coverage mask for masked-VAE families (derived from the `NA` pattern
  of `X` if omitted)

- groups:

  Optional sample group per row, used for the inner folds

- X_lib:

  For the PCA families: the spectral library the PCA is fitted on,
  normally every spectrum of the sensor with or without a value for
  `prop`. Each fold fits its PCA on the library minus the test fold's
  samples (matched by `lib_groups`), so no test spectrum shapes the
  basis. `NULL` fits the PCA on the fold's training rows only.

- lib_groups:

  Sample group per row of `X_lib`, on the same labels as `groups`

- lib_datasets, datasets:

  Contributing dataset of each row of `X_lib` and of `X`. When both are
  given (leave-one-dataset-out), every library spectrum of a dataset in
  the test fold is left out of the PCA, labelled for this property or
  not, so the held-out dataset is unseen by every fitted step.

- pca_scale:

  Scale each band to unit variance before the PCA (the OSSL choice; see
  [`.fit_pca()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/dot-fit_pca.md))

- ...:

  Extra args forwarded to per-fold trainers

## Value

List with per-fold metrics, their mean/SD, and `pooled`: metrics of all
out-of-fold predictions taken together, including `cor2` (squared
Pearson correlation, the R2 the OSSL models report), with `log_scale`
for log1p-modelled properties. The out-of-fold predictions themselves
are not returned or stored: they are one value per OSSL sample.
