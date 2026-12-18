# Train a model family for one instrument from its own labelled spectra

Builds a model family for the instrument that measured `spectra`, on the
OSSL grid within the instrument's range and with the OSSL preprocessing.
The model is Cubist + PCA (as
[`train_cubist_pca()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_cubist_pca.md))
or a PCA + soilVAE ensemble (as
[`train_pca_vae()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_pca_vae.md)).
`model = "auto"` picks Cubist for fewer than 1000 distinct soils
(`groups`) and the PCA-VAE from 1000 on: on the OSSL NeoSpectra library
the network was less accurate than Cubist with 150 or 400 soils, and
could fail on soils from another region, but was more accurate with
1600.

## Usage

``` r
train_sensor_model(
  spectra,
  y,
  prop,
  family_id,
  sensor_type = c("visnir", "mir"),
  groups = NULL,
  model = c("auto", "cubist", "pca_vae"),
  pretrain = FALSE,
  out_dir,
  n_components = 120L,
  n_seeds = 5L,
  cache_dir = ossl_cache_dir(),
  download_if_missing = FALSE,
  seed = 42L
)
```

## Arguments

- spectra:

  Data frame with a `Soil_ID` column and one column per wavelength (nm)
  or wavenumber (cm-1), as for
  [`predict_soil()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_soil.md)

- y:

  Lab values of `prop`, original units, one per row

- prop:

  Property name from `ossl_l1_properties` (sets the target transform and
  the OSSL column used for pretraining)

- family_id:

  Name of the new family, e.g. `"MyNeoSpectra"`

- sensor_type:

  `"visnir"` or `"mir"`

- groups:

  Optional sample label per row (see Details)

- model:

  `"auto"` (default), `"cubist"` or `"pca_vae"`

- pretrain:

  PCA-VAE only: pretrain on OSSL before fine-tuning (default `FALSE`);
  needs the OSSL files (downloaded from the official OSSL storage if
  missing and `download_if_missing = TRUE`)

- out_dir:

  Root directory for the family's files. There is no default: pass
  [`default_model_dir()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/default_model_dir.md)
  to keep the family where
  [`predict_soil()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_soil.md)
  looks for models, or
  [`tempdir()`](https://rdrr.io/r/base/tempfile.html) for a trial run.

- n_components, n_seeds:

  PCA size and ensemble size

- cache_dir, download_if_missing:

  Passed to
  [`ossl_prepare()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/ossl_prepare.md)

- seed:

  Seed of the train/test split

## Value

Invisibly, the held-out test metrics (original units)

## Details

With `pretrain = TRUE` (PCA-VAE only) the ensemble is first trained on
the OSSL library cut to the instrument's range together with the
instrument's training spectra, then fine-tuned on the instrument's
spectra. On NeoSpectra this did not improve on training with the
instrument's spectra alone, so it is off by default.

A grouped fifth of the samples is held out as a test set and the metrics
on it are saved with the model. Rows sharing a value of `groups` (for
example repeated scans of one soil) stay on the same side of every
split; give it whenever a soil was scanned more than once.

The family is saved under `out_dir/family_id` and used with
`predict_soil(df, family_id, model_dir = out_dir)`. Calling the function
again for another property adds that property to the family.
