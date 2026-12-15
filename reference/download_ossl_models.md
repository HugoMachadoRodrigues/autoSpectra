# Download the pre-trained OSSL models from Zenodo

Downloads the requested pre-trained model families and extracts them
into `model_dir`. The latest version is resolved through the Zenodo
record; each family is then fetched alone from the GitHub release of
that version (checked against its published SHA256 sums). If the release
cannot be reached, the full Zenodo archive (several GB) is downloaded
instead. After the first download, models are cached locally and loaded
from disk (or from the in-memory cache via
[`get_cached_model()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/get_cached_model.md))
on subsequent calls to
[`predict_soil()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_soil.md).

## Usage

``` r
download_ossl_models(
  family_id = .DEFAULT_DOWNLOAD,
  model_dir = .default_model_dir(),
  zenodo_record = .MODELS_ZENODO_RECORD,
  overwrite = FALSE,
  timeout_sec = 3600L
)
```

## Arguments

- family_id:

  Character vector of family IDs to download, any of:
  `"OSSL_VisNIR_Cubist"`, `"OSSL_MIR_Cubist"`,
  `"OSSL_NeoSpectra_Cubist"`; `"OSSL_VisNIR_PCAVAE"`,
  `"OSSL_MIR_PCAVAE"`, `"OSSL_NeoSpectra_PCAVAE"`;
  `"OSSL_VisNIR_PCAVAE_800"`, `"OSSL_VisNIR_PCAVAE_1000"`,
  `"OSSL_VisNIR_PCAVAE_1350"`, `"OSSL_MIR_PCAVAE_700_3800"` (instrument
  windows, used by
  [`predict_soil_agnostic()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_soil_agnostic.md));
  `"KSSL_VisNIR_Cubist"`, `"KSSL_MIR_Cubist"`, `"KSSL_VisNIR_PCAVAE"`,
  `"KSSL_MIR_PCAVAE"` (trained on the KSSL rows only), or `"all"`.
  Default: the full-coverage VisNIR and MIR PCA-VAE and Cubist families.
  PCA-VAE families need the soilVAE package to predict.

- model_dir:

  Local directory where models are stored. Default:
  `.default_model_dir()`.

- zenodo_record:

  Zenodo record ID (string); a concept ID resolves to its latest
  version. Normally left at default.

- overwrite:

  Logical. If `TRUE`, re-download even if models are already present.
  Default `FALSE`.

- timeout_sec:

  Download timeout in seconds (default 3600 = 1 h).

## Value

Invisible character vector of directories written.

## Quick-start workflow


    library(autoSpectra)
    download_ossl_models()                  # one-time setup
    predict_soil(df, "OSSL_VisNIR_PCAVAE")  # works immediately

## Examples

``` r
if (FALSE) { # \dontrun{
# Downloads about 30 MB per family to default_model_dir()
download_ossl_models("OSSL_VisNIR_Cubist")
} # }
```
