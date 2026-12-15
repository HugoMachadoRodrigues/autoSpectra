# Build the training inputs for one model family

Build the training inputs for one model family

## Usage

``` r
.family_training_inputs(fam, joined_df)
```

## Arguments

- fam:

  Family entry from `model_registry`

- joined_df:

  Data frame from
  [`ossl_prepare()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/ossl_prepare.md)

## Value

List with

- X:

  model-ready matrix for Cubist families
  ([`prepare_model_input()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/prepare_model_input.md))

- X_raw:

  for masked-VAE families: the resampled, unpreprocessed spectra with
  uncovered bands `NA` (what
  [`train_maskedVAE()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_maskedVAE.md)
  expects); `NULL` otherwise

- mask:

  coverage mask

- has_spectra:

  rows with at least one covered band

- groups:

  sample group per row
  ([`.ossl_sample_groups()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/dot-ossl_sample_groups.md))
