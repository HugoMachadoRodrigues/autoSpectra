# Resample a spectral matrix to a target wavelength grid via linear interpolation

Target positions outside a row's measured range are `NA`, and so are
positions inside a gap in the measurements wider than `max_gap`: a
straight line drawn across a missing region is not a measurement, and
the coverage mask built from the result must not call it covered.

## Usage

``` r
resample_to_grid(M, src_wl, target_wl, max_gap = NULL)
```

## Arguments

- M:

  Numeric matrix (rows = samples, cols = source wavelengths)

- src_wl:

  Numeric vector of source wavelength positions

- target_wl:

  Numeric vector of target wavelength positions

- max_gap:

  Widest gap between two measured positions that is still interpolated
  across, in the units of `src_wl`. Default: 5 times the median source
  spacing.

## Value

Numeric matrix resampled to target_wl

## Details

Rows with fewer than 2 finite values are left entirely `NA`.

## Examples

``` r
M <- matrix(runif(3 * 50, 0.2, 0.6), nrow = 3)
X <- resample_to_grid(M, src_wl = seq(400, 2500, length.out = 50),
                      target_wl = seq(400, 2500, by = 100))
dim(X)
#> [1]  3 22
```
