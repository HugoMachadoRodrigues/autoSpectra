# Build random 10-fold indices (Safanelli default)

Build random 10-fold indices (Safanelli default)

## Usage

``` r
random_kfold(n, k = 10L, seed = 42L, groups = NULL)
```

## Arguments

- n:

  Number of samples

- k:

  Number of folds (default 10)

- seed:

  RNG seed

- groups:

  Optional vector of length `n`; rows sharing a value are always in the
  same fold (e.g. repeat visits of one LUCAS point)

## Value

List of length k; each element is integer vector of test indices

## Examples

``` r
folds <- random_kfold(20, k = 5)
lengths(folds)
#> [1] 4 4 4 4 4
```
