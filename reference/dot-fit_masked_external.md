# Fit the masked soilVAE in its own Python process

Used by
[`train_maskedVAE()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/train_maskedVAE.md)
when `options(autoSpectra.vae_device = "gpu")`. PyTorch cannot be loaded
in the R session next to data.table (two OpenMP runtimes crash the
process), so the fit runs in `inst/python/fit_masked_vae.py` with the
Keras torch backend, which uses the Apple GPU when present. The matrices
go through a private temporary folder that is deleted afterwards.

## Usage

``` r
.fit_masked_external(fit_set, val_set, d_spec, settings, label = "")
```

## Value

`list(model, val_prediction_loss)` or `NULL`

## Details

A watchdog kills the process when it stops reporting progress
(`autoSpectra.vae_stall_sec`, default 180 s; the first report may take
`autoSpectra.vae_startup_sec`, default 600 s). Any failure returns
`NULL` and the caller fits on the CPU instead.
