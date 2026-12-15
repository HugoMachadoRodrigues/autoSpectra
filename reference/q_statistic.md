# Compute the Q-statistic for each row of a PCA residual matrix

Q_i = e_i %\*% e_i^T (eq. 2 in Safanelli 2025).

## Usage

``` r
q_statistic(E)
```

## Arguments

- E:

  Numeric matrix of PCA residuals (X - X_hat)

## Value

Numeric vector of Q values, length nrow(E)

## Examples

``` r
E <- matrix(rnorm(20), nrow = 5)
q_statistic(E)
#> [1] 0.9730676 4.5921778 2.8787571 1.6397437 2.2461039
```
