# Apply Standard Normal Variate (SNV) row-wise

Per Safanelli et al. 2025: SNV is the canonical OSSL preprocessing step,
selected through the SS4GG ring-trial experiment for its ability to
remove instrument-specific scaling and particle-size scattering effects.

## Usage

``` r
apply_snv(M)
```

## Arguments

- M:

  Numeric matrix

## Value

SNV-transformed matrix

## Examples

``` r
M <- matrix(runif(3 * 50, 0.2, 0.6), nrow = 3)
rowMeans(apply_snv(M))
#> [1] -1.288206e-16 -3.608225e-18 -2.430001e-16
```
