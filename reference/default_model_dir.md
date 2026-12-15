# Default directory for downloaded and trained models

Models are stored in the user data directory given by
`tools::R_user_dir("autoSpectra", "data")`, in a `models` subfolder,
unless the option `autoSpectra.model_dir` points elsewhere (for example
`options(autoSpectra.model_dir = "models")` to use a folder of the
working directory).

## Usage

``` r
default_model_dir()
```

## Value

Character path (the directory is not created).

## Examples

``` r
default_model_dir()
#> [1] "/home/runner/.local/share/R/autoSpectra/models"
```
