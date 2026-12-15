# Compute Hotelling T2 and in-domain flag for new spectra against a fitted PCA

Compute Hotelling T2 and in-domain flag for new spectra against a fitted
PCA

## Usage

``` r
predict_hotelling_t2(pca, X_new, ucl_t2)
```

## Arguments

- pca:

  Fitted PCA list (from
  [`.fit_pca()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/dot-fit_pca.md))

- X_new:

  Numeric matrix of new (preprocessed) spectra

- ucl_t2:

  Limit (empirical, from the model's metrics, or from
  [`hotelling_t2_ucl()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/hotelling_t2_ucl.md))

## Value

Data frame with columns `t2`, `ucl_t2`, `in_domain`; `t2` is `NA` when
the PCA has no component variances
