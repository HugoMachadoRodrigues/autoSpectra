# Load the OSSL NeoSpectra library for model training

Reads the NeoSpectra handheld NIR library of the OSSL (1350-2550 nm,
several units per soil; Sanderman et al. 2023) from the official OSSL
storage. One row per scan. `sample_group` names the soil, so every scan
of a soil stays on one side of any split.

## Usage

``` r
neospectra_prepare(
  cache_dir = ossl_cache_dir(),
  properties = ossl_l1_properties,
  download_if_missing = FALSE,
  include_africa = FALSE
)
```

## Arguments

- cache_dir:

  Cache directory

- properties:

  Soil properties to include

- download_if_missing:

  Download missing files into `cache_dir` (default `FALSE`: nothing is
  written unless asked)

- include_africa:

  Keep the African soils (default `FALSE`)

## Value

Data frame with `Soil_ID` (scan id), spectral columns named by
wavelength, `sample_group`, `country`, `dataset.code_ascii_txt` and one
column per property

## Details

By default the 90 African soils (Ghana, Nigeria, Kenya) are left out:
they are the external test set of Safanelli et al. (2025, Table 6), not
part of their cross-validation.

Lab values come from the OSSL lab table, joined as the OSSL models do
(ossl-models, `script_03h0`): the soils are KSSL archive samples, and an
OSSL MIR or VisNIR scan id of the form `<sample>XS` / `<sample>XN` names
the NeoSpectra `id.sample_local_c`. 1976 of the 2106 soils join this
way. Soils that do not join (the African ones, kept only with
`include_africa = TRUE`) take their values from the NeoSpectra lab file
instead.
