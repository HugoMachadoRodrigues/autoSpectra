# Predict soil properties from a spectral data frame

Resamples user spectra to the family's canonical grid, applies the
family's preprocessing pipeline (Safanelli's SNV for Cubist; SG-smooth +
masked SNV for masked VAE), generates a per-sample coverage mask from
the resampled `NA` pattern, and dispatches to the appropriate model
loader.

## Usage

``` r
predict_soil(
  df,
  family_id,
  properties = NULL,
  model_dir = .default_model_dir(),
  disable_pp = FALSE,
  with_pi = FALSE,
  confidence = 0.68
)
```

## Arguments

- df:

  Data frame with a `Soil_ID` column and numeric spectral columns named
  by wavelength (nm) or wavenumber (cm-1)

- family_id:

  Family identifier from `model_registry`

- properties:

  Properties to predict (default: all)

- model_dir:

  Root directory where models are stored

- disable_pp:

  Skip preprocessing (debug only)

- with_pi:

  Include prediction intervals when available (Cubist family)

- confidence:

  Confidence level for prediction intervals (default 0.68; models
  trained with this version support 0.50 to 0.99)

## Value

Data frame with `Soil_ID`, one column per predicted property, and (when
`with_pi=TRUE`) `*_lo`/`*_hi` interval columns

## Examples

``` r
# \donttest{
# Downloads the Cubist models (about 30 MB) into a temporary directory
d <- file.path(tempdir(), "autoSpectra-models")
download_ossl_models("OSSL_VisNIR_Cubist", model_dir = d)
#> autoSpectra: [OSSL_VisNIR_Cubist] already downloaded (23 model artefacts in '/tmp/RtmpiryMSs/autoSpectra-models/OSSL_VisNIR_Cubist/models').
#>   Use overwrite = TRUE to re-download.

# One made-up reflectance spectrum, 400-2500 nm every 2 nm, for illustration;
# real input has one row per sample and one column per wavelength (nm)
wl   <- seq(400, 2500, by = 2)
refl <- 0.10 + 0.30 * (wl - 400) / 2100 - 0.05 * exp(-((wl - 1900) / 40)^2)
spectra <- data.frame(Soil_ID = "S1", t(refl), check.names = FALSE)
names(spectra)[-1] <- wl

predict_soil(spectra, "OSSL_VisNIR_Cubist", properties = c("oc", "clay.tot"),
             model_dir = d, with_pi = TRUE)
#>   Soil_ID       oc   oc_lo    oc_hi clay.tot clay.tot_lo clay.tot_hi
#> 1      S1 20.52879 4.69577 80.37423 38.56294    30.71554    46.41034
# }
```
