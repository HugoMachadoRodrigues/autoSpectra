# Load a saved soilVAE model and its scaler

Load a saved soilVAE model and its scaler

## Usage

``` r
load_soilVAE(family_id, prop, model_dir = .default_model_dir())
```

## Arguments

- family_id:

  Family identifier

- prop:

  Soil property name

- model_dir:

  Root model directory (default: see
  [`default_model_dir`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/default_model_dir.md))

## Value

List with `model` (keras) and `scaler`
