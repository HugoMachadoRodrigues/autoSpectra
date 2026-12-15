# Choose the window family for each spectrum

Choose the window family for each spectrum

## Usage

``` r
.agnostic_route(df, sensor)
```

## Arguments

- df:

  Data frame as for
  [`predict_soil()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/predict_soil.md)

- sensor:

  `"visnir"` or `"mir"`

## Value

Character vector, one family id per row (`NA` when no window is fully
covered)
