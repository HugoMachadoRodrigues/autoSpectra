# Load a saved PCA-VAE ensemble

Load a saved PCA-VAE ensemble

## Usage

``` r
load_pca_vae(family_id, prop, model_dir = .default_model_dir())
```

## Arguments

- family_id:

  Family ID

- prop:

  Soil property name

- model_dir:

  Root model directory

## Value

List with `pca`, `models` (soilVAE models) and `conformal` (interval
calibration, or `NULL`)
