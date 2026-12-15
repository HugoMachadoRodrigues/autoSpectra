# Compute applicability-domain scores for new spectra

Dispatches to the PCA checks (Cubist and PCA-VAE families, which share
the PCA input) or Mahalanobis on latent space (masked VAE family).

## Usage

``` r
predict_applicability(df, family_id, prop, model_dir = .default_model_dir())
```

## Arguments

- df:

  Data frame with `Soil_ID` + spectral columns

- family_id:

  Family identifier

- prop:

  Soil property name (latent statistics are per-property for VAE)

- model_dir:

  Root model directory

## Value

Data frame with columns: `Soil_ID`, `score`, `threshold`, `in_domain`,
plus `method` attribute. For the PCA families `score` and `threshold`
are the Q-statistic and its limit, and the data frame adds `t2` and
`t2_threshold` (Hotelling T2 and its limit), `in_domain_q` and
`in_domain_t2` (each check on its own); `in_domain` requires both.
`in_domain_t2` is `NA` for a model with no recorded T2 limit, and
`in_domain` then follows the Q-statistic alone. PCA-VAE families add
`ensemble_sd` (spread of the ensemble members, modelling scale),
`sd_threshold` (95th percentile of that spread on the calibration data)
and `confident` (`ensemble_sd <= sd_threshold`). A prediction with
`confident = FALSE` comes from members that disagree, and carries most
of the large errors; `confident` is `NA` for models trained before the
threshold was recorded.

## Details

The PCA checks are two. The Q-statistic is the part of the spectrum the
principal components cannot reproduce: a spectrum with features the
training spectra do not have. Hotelling T2 is the distance along the
components: a spectrum made of known features in proportions the
training spectra do not have. Both limits are the 99th percentile of the
training spectra, so about 1\\ each. A spectrum is in domain when it
passes both.
