# Apply Savitzky-Golay filter row-wise to a spectral matrix

Missing bands (`NA`) are respected: each contiguous run of finite bands
is filtered on its own and NAs stay NA, so an instrument that covers
only part of the range is smoothed exactly as it would be if measured
alone. Rows that share the same coverage are filtered together for
speed.

## Usage

``` r
apply_sg_matrix(M, m = 11, p = 2, d = 0)
```

## Arguments

- M:

  Numeric matrix (rows = samples, cols = wavelengths)

- m:

  Window length in bands (odd; total window, not half-window)

- p:

  Polynomial order

- d:

  Derivative order (0 = smooth, 1 = first derivative)

## Value

Filtered matrix with the same dimensions and column names

## Examples

``` r
M <- matrix(runif(3 * 50, 0.2, 0.6), nrow = 3)
dim(apply_sg_matrix(M, m = 11, p = 2))
#> [1]  3 50
```
