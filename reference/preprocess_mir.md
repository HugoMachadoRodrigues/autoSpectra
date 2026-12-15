# Canonical Safanelli preprocessing for MIR (absorbance input)

Canonical Safanelli preprocessing for MIR (absorbance input)

## Usage

``` r
preprocess_mir(M)
```

## Arguments

- M:

  Numeric matrix of absorbance values

## Value

SNV-preprocessed matrix

## Examples

``` r
M <- matrix(runif(3 * 1701, 0.2, 1.5), nrow = 3)
dim(preprocess_mir(M))
#> [1]    3 1701
```
