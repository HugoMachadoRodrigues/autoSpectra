# Turn resampled spectra into the matrix a model consumes

The single place where training and prediction meet. Uncovered bands
travel through the whole pipeline as `NA` (absorbance, smoothing and SNV
all ignore them) and are set to 0 only at the very end. Filling them
earlier is what used to turn a missing band into a fake absorbance
spike.

## Usage

``` r
prepare_model_input(X_res, steps, mask = NULL)
```

## Arguments

- X_res:

  Matrix from
  [`resample_to_grid()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/resample_to_grid.md);
  `NA` = not covered

- steps:

  Preprocessing steps (a family's `preprocess` field)

- mask:

  Optional coverage mask; derived from the `NA` pattern if omitted

## Value

List with `X` (model-ready, no `NA`) and `mask`
