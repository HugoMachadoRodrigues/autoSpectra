# Squared Mahalanobis distance against a multivariate Gaussian (mu, Sigma)

Squared Mahalanobis distance against a multivariate Gaussian (mu, Sigma)

## Usage

``` r
mahalanobis_d2(Z, mu, Sigma)
```

## Arguments

- Z:

  Numeric matrix of latent vectors (rows = samples, cols = latent dim)

- mu:

  Numeric vector (length = latent dim)

- Sigma:

  Numeric matrix (latent dim x latent dim)

## Value

Numeric vector of D^2 values, length nrow(Z)

## Examples

``` r
Z <- matrix(rnorm(20), nrow = 10)
mahalanobis_d2(Z, mu = colMeans(Z), Sigma = stats::cov(Z))
#>  [1] 0.8781456 1.3064258 2.5307128 0.4380377 3.7047014 3.7187756 2.0937131
#>  [8] 0.5867617 2.5187260 0.2240004
```
