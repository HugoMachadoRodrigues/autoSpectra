# Score predictions in original units, with the bounded back-transform

The single place training code should compute metrics for a transformed
property, so every family scores the same way.

## Usage

``` r
metrics_original_scale(y_true_model, y_pred_model, prop, bounds = NULL)
```

## Arguments

- y_true_model:

  Observed values on the modelling scale

- y_pred_model:

  Predicted values on the modelling scale

- prop:

  Property name

- bounds:

  List from
  [`target_bounds()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/target_bounds.md)
  (typically built from the training targets), or `NULL`

## Value

List of metrics from
[`metrics_from_y()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/metrics_from_y.md),
in original units. For log1p-transformed properties it also carries
`log_scale`: the same metrics on the log1p scale, which is how Safanelli
et al. (2025, S2 Table) report them, so the two can be compared
directly.

## Examples

``` r
y <- log1p(c(0.5, 1, 2, 4, 8))
str(metrics_original_scale(y, y + 0.05, "oc"))
#> List of 6
#>  $ RMSE     : num 0.252
#>  $ Bias     : num 0.21
#>  $ R2       : num 0.991
#>  $ RPIQ     : num 11.9
#>  $ CCC      : num 0.996
#>  $ log_scale:List of 5
#>   ..$ RMSE: num 0.05
#>   ..$ Bias: num 0.05
#>   ..$ R2  : num 0.994
#>   ..$ RPIQ: num 18.3
#>   ..$ CCC : num 0.997
```
