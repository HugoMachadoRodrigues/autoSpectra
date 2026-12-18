# Pack the spectrum and its coverage mask side by side into a single 2\*d-wide matrix for masked-VAE input

Pack the spectrum and its coverage mask side by side into a single
2\*d-wide matrix for masked-VAE input

## Usage

``` r
.pack_masked_input(spec, mask)
```

## Value

A numeric matrix with the same number of rows as `spec` and twice its
columns: the spectrum followed by its mask.
