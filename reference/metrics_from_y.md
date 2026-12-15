# Compute prediction metrics (RMSE, Bias, R², RPIQ, CCC)

Compute prediction metrics (RMSE, Bias, R², RPIQ, CCC)

## Usage

``` r
metrics_from_y(y_true, y_pred)
```

## Arguments

- y_true:

  Numeric vector of observed values

- y_pred:

  Numeric vector of predicted values

## Value

Named list: RMSE, Bias, R2, RPIQ, CCC (Lin's concordance)

## Examples

``` r
obs <- c(1.2, 2.5, 3.1, 4.8, 5.0)
metrics_from_y(obs, obs + c(0.1, -0.2, 0.3, -0.1, 0.2))
#> $RMSE
#> [1] 0.1949359
#> 
#> $Bias
#> [1] 0.06
#> 
#> $R2
#> [1] 0.9814235
#> 
#> $RPIQ
#> [1] 11.79875
#> 
#> $CCC
#> [1] 0.9908627
#> 
```
