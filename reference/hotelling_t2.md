# Hotelling T2 of PCA scores

\\T^2_i = \sum_k t\_{ik}^2 / \lambda_k\\, where \\\lambda_k\\ is the
variance of component \\k\\ in the data the PCA was fitted on.

## Usage

``` r
hotelling_t2(scores, sdev)
```

## Arguments

- scores:

  Numeric matrix of PC scores (rows = samples)

- sdev:

  Standard deviation of each component (length `ncol(scores)`)

## Value

Numeric vector of T2 values, length `nrow(scores)`

## Examples

``` r
S <- matrix(rnorm(30), nrow = 10)
hotelling_t2(S, sdev = apply(S, 2, sd))
#>  [1] 6.7867597 1.5230489 4.2050927 2.9559615 5.6939250 1.2543935 4.2335481
#>  [8] 0.2926226 1.7777007 0.4123673
```
