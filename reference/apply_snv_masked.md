# Apply SNV using only the masked (covered) bands of each row

For each row, the mean and SD are computed using only the columns where
`mask == 1`. The same row is then z-normalised across all columns
(covered + uncovered), and uncovered positions are zero-filled so the
VAE encoder sees a numerically stable input.

## Usage

``` r
apply_snv_masked(M, mask)
```

## Arguments

- M:

  Numeric matrix (rows = samples, cols = wavelengths/wavenumbers)

- mask:

  Binary matrix of the same shape (1 = covered, 0 = missing)

## Value

SNV matrix; uncovered positions set to 0

## Details

This is the SNV variant used by the masked-VAE families: it makes the
normalisation invariant to which instrument covered which bands.

## Examples

``` r
M <- matrix(runif(12), nrow = 2)
mask <- matrix(1, nrow = 2, ncol = 6); mask[1, 5:6] <- 0
apply_snv_masked(M, mask)
#>            [,1]       [,2]      [,3]       [,4]     [,5]      [,6]
#> [1,] -1.6194246  0.2791155  1.118119  0.2221901 0.000000 0.0000000
#> [2,]  0.8878396 -0.8085486 -1.170089 -0.9982127 1.116859 0.9721516
```
