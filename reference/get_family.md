# Lookup a model family

Built-in families come from `model_registry`; families made by
[`train_sensor_model()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_sensor_model.md)
are read from `model_dir`.

## Usage

``` r
get_family(id, model_dir = .default_model_dir())
```

## Arguments

- id:

  Family ID string

- model_dir:

  Root model directory searched for families made by
  [`train_sensor_model()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_sensor_model.md)

## Value

Named list describing the family

## Examples

``` r
fam <- get_family("OSSL_VisNIR_PCAVAE")
fam$label
#> [1] "OSSL VisNIR — PCA(120) + soilVAE ensemble (full coverage)"
```
