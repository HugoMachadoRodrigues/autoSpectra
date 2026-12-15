# Launch the autoSpectra Shiny application

Opens the interactive soil spectral prediction interface in the default
browser. Models must have been trained and saved to `model_dir` before
launching.

## Usage

``` r
run_autoSpectra(model_dir = .default_model_dir(), ...)
```

## Arguments

- model_dir:

  Directory containing trained model subdirectories. Defaults to
  [`default_model_dir()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/default_model_dir.md).

- ...:

  Additional arguments passed to
  [`shiny::runApp()`](https://rdrr.io/pkg/shiny/man/runApp.html)

## Value

Invisible NULL (called for side effect)

## Examples

``` r
if (interactive()) run_autoSpectra()
```
