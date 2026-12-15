# Safe shiny::validate wrapper

Safe shiny::validate wrapper

## Usage

``` r
vneed(condition, message = "Validation failed.")
```

## Arguments

- condition:

  Logical condition to test

- message:

  Error message to show if condition is FALSE

## Value

Called for its side effect in a 'shiny' app: stops rendering with
`message` when `condition` is `FALSE`.
