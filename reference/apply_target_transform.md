# Forward log1p transform for properties whose policy asks for it

Forward log1p transform for properties whose policy asks for it

## Usage

``` r
apply_target_transform(y, prop)
```

## Arguments

- y:

  Numeric vector of raw values

- prop:

  Property name; the transform is applied only when it appears in
  `ossl_l1_log_transform`

## Value

Numeric vector on the modelling scale; values outside the property's
physical range (e.g. silt above 100%) are set to NA

## Examples

``` r
apply_target_transform(c(0.5, 2, 10), "oc")      # log1p
#> [1] 0.4054651 1.0986123 2.3978953
apply_target_transform(c(5, 30, 60), "clay.tot")  # unchanged
#> [1]  5 30 60
```
