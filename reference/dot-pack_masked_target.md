# Pack the target spectrum and its mask side by side for the masked-MSE reconstruction target

Pack the target spectrum and its mask side by side for the masked-MSE
reconstruction target

## Usage

``` r
.pack_masked_target(spec, mask)
```

## Value

A numeric matrix with the same number of rows as `spec` and twice its
columns: the target spectrum followed by its mask.
