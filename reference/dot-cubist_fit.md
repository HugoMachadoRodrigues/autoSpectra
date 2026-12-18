# Fit / predict a Cubist model on a matrix of predictors

Cubist 1.0 requires named predictor columns in `cubist()` and a data
frame in [`predict()`](https://rdrr.io/r/stats/predict.html); earlier
versions also accept both. These wrappers name unnamed columns
`PC1, PC2, ...` and convert to a data frame.

## Usage

``` r
.cubist_fit(x, y, ...)

.cubist_predict(mdl, newdata)
```

## Arguments

- x, newdata:

  Numeric matrix of predictors (e.g. PCA scores)

- y:

  Response

- ...:

  Passed to
  [`Cubist::cubist()`](http://topepo.github.io/Cubist/reference/cubist.default.md)

- mdl:

  Fitted Cubist model

## Value

`.cubist_fit()` returns a fitted model of class `cubist`;
`.cubist_predict()` returns a numeric vector with one prediction per row
of `newdata`.
