# Predict soil properties from spectra of any instrument range

Sensor-agnostic prediction: each spectrum goes to the PCA-VAE model of
the widest instrument window it fully covers. VisNIR windows: 400-2500
nm (the full-coverage PCA-VAE), 800-2500, 1000-2500 and 1350-2500 nm.
MIR windows: 600-4000 cm-1 (full coverage) and 700-3800 cm-1.

## Usage

``` r
predict_soil_agnostic(
  df,
  sensor = c("visnir", "mir"),
  properties = NULL,
  model_dir = .default_model_dir(),
  with_pi = FALSE,
  confidence = 0.68
)
```

## Arguments

- df:

  Data frame with a `Soil_ID` column and numeric spectral columns named
  by wavelength (nm) or wavenumber (cm-1)

- sensor:

  `"visnir"` or `"mir"`

- properties:

  Properties to predict (default: all)

- model_dir:

  Root directory where models are stored

- with_pi:

  Include prediction intervals when available (Cubist family)

- confidence:

  Confidence level for prediction intervals (default 0.68; models
  trained with this version support 0.50 to 0.99)

## Value

Data frame as from
[`predict_soil()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_soil.md),
plus a `model_family` column naming the window model used for each row.
Rows that cover no window get `NA` predictions and a warning.

## Examples

``` r
if (FALSE) { # \dontrun{
# Not run: the PCA-VAE window models need Python with TensorFlow (through
# the 'soilVAE' package) and a download of about 1 GB.
d <- default_model_dir()
download_ossl_models(c("OSSL_VisNIR_PCAVAE", "OSSL_VisNIR_PCAVAE_800",
  "OSSL_VisNIR_PCAVAE_1000", "OSSL_VisNIR_PCAVAE_1350"), model_dir = d)
# 'spectra': a data frame with Soil_ID and one column per wavelength (nm)
predict_soil_agnostic(spectra, sensor = "visnir", model_dir = d)
} # }
```
