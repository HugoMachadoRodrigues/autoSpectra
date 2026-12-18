# Train a PCA-VAE ensemble for one soil property

Uses the same 80/20 split (grouped, seed 42) and the same 120-component
PCA as
[`train_cubist_pca()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_cubist_pca.md),
then fits `n_seeds` supervised VAEs from the soilVAE package on the PC
scores. A grouped tenth of the training rows is held out for early
stopping. The held-out 20\\ halves: one calibrates the prediction
intervals, the other measures their coverage; point metrics use all of
it.

## Usage

``` r
train_pca_vae(
  X,
  y,
  family_id,
  prop,
  out_dir,
  n_components = 120L,
  n_seeds = 5L,
  hidden_enc = c(256L, 128L),
  hidden_dec = c(128L, 256L),
  latent_dim = 32L,
  epochs = 200L,
  batch_size = 256L,
  patience = 15L,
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

- n_seeds:

  Number of ensemble members (default 5)

- hidden_enc, hidden_dec, latent_dim:

  Network sizes passed to
  [`soilVAE::vae_build()`](https://rdrr.io/pkg/soilVAE/man/vae_build.html)

- epochs, batch_size, patience:

  Training settings passed to
  [`soilVAE::vae_fit()`](https://rdrr.io/pkg/soilVAE/man/vae_fit.html)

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

Invisible `TRUE`, or `NULL` when skipped

## Details

Prediction intervals are normalised conformal intervals whose width
follows the spread of the ensemble members, so uncertain samples get
wider intervals.
