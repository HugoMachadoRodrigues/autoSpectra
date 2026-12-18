# Read a family description saved next to its models

Families made by
[`train_sensor_model()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_sensor_model.md)
are not in `model_registry`; their description is stored in
`<model_dir>/<family_id>/family.rds`.

## Usage

``` r
.custom_family(id, model_dir)
```

## Value

The family description (a list, as in `model_registry`) read from
`family.rds`, or `NULL` when the file does not exist.
