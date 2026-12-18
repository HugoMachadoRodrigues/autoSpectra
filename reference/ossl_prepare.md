# Convenience: load and join all OSSL data for a given sensor type

Downloads data if not yet cached, then returns a joined data frame ready
for model training.

## Usage

``` r
ossl_prepare(
  sensor_type = c("visnir", "mir", "neospectra"),
  cache_dir = ossl_cache_dir(),
  properties = ossl_l1_properties,
  download_if_missing = FALSE
)
```

## Arguments

- sensor_type:

  "visnir", "mir" or "neospectra" (the OSSL NeoSpectra library, see
  [`neospectra_prepare()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/neospectra_prepare.md))

- cache_dir:

  Cache directory

- properties:

  Soil properties to include

- download_if_missing:

  Download missing files into `cache_dir` (default `FALSE`: nothing is
  written unless asked)

## Value

Data frame with Soil_ID + spectral + soil property columns
