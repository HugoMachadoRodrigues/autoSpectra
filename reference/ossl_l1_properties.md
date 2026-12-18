# All OSSL Level-1 harmonized soil property variable names (43 targets)

The 42 properties modelled by Safanelli et al. (2025, Table 2 and S2
Table) plus `s.ext`. Where OSSL holds the same element by two lab
methods, the Mehlich-3 version carries a `.m3` suffix and Bray-1
phosphorus a `.bray` suffix.

## Usage

``` r
ossl_l1_properties
```

## Format

A character vector of property codes.

## Value

A character vector of OSSL Level-1 property codes (for example `"oc"`
for organic carbon), one per soil property the models can predict.

## Examples

``` r
head(ossl_l1_properties)
#> [1] "oc"       "c.tot"    "n.tot"    "clay.tot" "silt.tot" "sand.tot"
```
