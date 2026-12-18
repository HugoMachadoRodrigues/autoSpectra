# Reconstruct spectra from the first n PC scores (for Q-statistic)

Reconstruct spectra from the first n PC scores (for Q-statistic)

## Usage

``` r
.reconstruct_pca(pca, scores)
```

## Value

A numeric matrix of reconstructed spectra, one row per row of `scores`
and one column per band of the original input.
