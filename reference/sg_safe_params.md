# Compute safe SG parameters given available number of columns

Compute safe SG parameters given available number of columns

## Usage

``` r
sg_safe_params(m, p, ncols)
```

## Arguments

- m:

  Window length in bands (made odd if even)

- p:

  Polynomial order

- ncols:

  Number of spectral columns available

## Value

Adjusted list(m, p), or NULL if no valid window fits
