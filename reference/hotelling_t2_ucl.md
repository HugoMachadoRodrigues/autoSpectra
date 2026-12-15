# F-distribution limit for Hotelling T2 of a new observation

\$\$T^2\_{lim} = \frac{k (n - 1)(n + 1)}{n (n - k)} F\_{1-\alpha}(k, n -
k)\$\$ (Jackson 1991; Nomikos and MacGregor 1995). It assumes normally
distributed scores; the models record an empirical limit instead when
they are trained, and this one is used only for models trained without
it.

## Usage

``` r
hotelling_t2_ucl(n, k, alpha = 0.01)
```

## Arguments

- n:

  Number of spectra the PCA was fitted on

- k:

  Number of components

- alpha:

  Significance level (default 0.01)

## Value

Numeric scalar limit

## Examples

``` r
hotelling_t2_ucl(n = 50000, k = 120)
#> [1] 159.3979
```
