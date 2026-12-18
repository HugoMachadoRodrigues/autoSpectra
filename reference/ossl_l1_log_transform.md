# Properties that Safanelli log1p-transforms before fitting

Per Safanelli et al. 2025 (Methods, p.10): "Except for clay, silt, sand,
pH H2O, and pH CaCl2, all other soil properties were natural-log
transformed (with offset = 1, log1p() R function) to improve the
prediction performance of soil properties with highly skewed
distribution."

## Usage

``` r
ossl_l1_log_transform
```

## Format

A character vector of property codes.

## Value

A character vector with the subset of `ossl_l1_properties` that are
modelled on the `log1p` scale and back-transformed with `expm1` after
prediction.

## Examples

``` r
"oc" %in% ossl_l1_log_transform
#> [1] TRUE
```
