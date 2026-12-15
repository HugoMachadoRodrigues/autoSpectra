# Check whether pre-trained models are available locally

Counts both `.keras` (VAE), `.h5` (legacy VAE), and `_cubist.rds`
(Cubist baseline) artefacts.

## Usage

``` r
models_available(
  family_id = .PUBLISHED_FAMILIES,
  model_dir = .default_model_dir()
)
```

## Arguments

- family_id:

  Family ID

- model_dir:

  Root model directory

## Value

Named logical vector: `TRUE` if at least one trained model is found

## Examples

``` r
models_available("OSSL_VisNIR_Cubist", model_dir = tempdir())
#> OSSL_VisNIR_Cubist 
#>              FALSE 
```
