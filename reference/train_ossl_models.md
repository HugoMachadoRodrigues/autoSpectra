# Train models for all properties of one model family using OSSL data

Dispatches to
[`train_maskedVAE()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_maskedVAE.md),
[`train_cubist_pca()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_cubist_pca.md)
or
[`train_soilVAE()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_soilVAE.md)
depending on the family's `algorithm` field, with the same preprocessing
[`predict_soil()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_soil.md)
applies.

## Usage

``` r
train_ossl_models(
  family_id,
  out_dir = .default_model_dir(),
  cache_dir = ossl_cache_dir(),
  properties = NULL,
  download_if_missing = TRUE,
  ...
)
```

## Arguments

- family_id:

  Family ID from `model_registry`

- out_dir:

  Output root (default `.default_model_dir()`, see
  [`default_model_dir`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/default_model_dir.md))

- cache_dir:

  OSSL cache directory

- properties:

  Properties to train (default: all in family)

- download_if_missing:

  Auto-download OSSL data if missing

- ...:

  Extra args passed to the per-property trainer

## Value

Invisible named list of per-property results
