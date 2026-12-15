# Round predictions and rename columns to display labels

Round predictions and rename columns to display labels

## Usage

``` r
format_predictions(preds, digits = 2)
```

## Arguments

- preds:

  Data frame from
  [`predict_soil()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_soil.md)

- digits:

  Number of decimal places (default 2)

## Value

Data frame with rounded values and human-readable column names

## Examples

``` r
preds <- data.frame(Soil_ID = c("a", "b"), oc = c(1.234, 2.345))
format_predictions(preds)
#>   Soil_ID Organic Carbon (OC, %)
#> 1       a                   1.23
#> 2       b                   2.35
```
