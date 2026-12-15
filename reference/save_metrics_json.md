# Save per-model metrics JSON (RMSE, R2, RPIQ, conformal quantiles, latent stats)

Save per-model metrics JSON (RMSE, R2, RPIQ, conformal quantiles, latent
stats)

## Usage

``` r
save_metrics_json(path_base, metrics, conf_q, latent)
```

## Arguments

- path_base:

  File path base (no extension)

- metrics:

  List from metrics_from_y()

- conf_q:

  List with q90 and q95 conformal quantiles

- latent:

  List with mu, Sigma, df, thr95

  The file holds metrics and aggregate model statistics only. Per-band
  training ranges
  ([`feature_minmax()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/feature_minmax.md))
  were stored here until 0.4.0; nothing read them, and each value was
  one training sample's extreme, so they are no longer published.

## Value

Called for its side effect: writes `<path_base>_metrics.json`.
