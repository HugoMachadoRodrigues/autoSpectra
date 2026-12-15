# Split indices into train / calibration / test sets

With `groups`, every member of a group lands in the same set. Use it
when several rows are the same physical sample: in OSSL VisNIR, LUCAS
revisited the same points in 2009 and 2015, and a random split that puts
one visit in training and the other in test measures recall, not
prediction.

## Usage

``` r
split_idx(
  n,
  seed = 42,
  p_train = 0.6,
  p_cal = 0.2,
  p_test = 0.2,
  groups = NULL
)
```

## Arguments

- n:

  Total number of samples

- seed:

  Random seed for reproducibility

- p_train:

  Fraction for training

- p_cal:

  Fraction for calibration (conformal prediction)

- p_test:

  Fraction for test

- groups:

  Optional vector of length `n`; rows sharing a value are kept together.
  Set sizes then match the fractions approximately.

## Value

Named list with integer index vectors: train, calib, test

## Examples

``` r
str(split_idx(100))
#> List of 3
#>  $ train: int [1:60] 49 65 25 74 18 100 47 24 71 89 ...
#>  $ calib: int [1:20] 44 35 76 16 28 51 94 56 69 78 ...
#>  $ test : int [1:20] 7 53 73 13 82 62 59 75 46 1 ...
```
