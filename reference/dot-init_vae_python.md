# Initialise VAE Python classes (idempotent)

Defines the Sampling layer, KL annealing callback, and a masked-MSE
reconstruction loss in Python via reticulate.

## Usage

``` r
.init_vae_python()
```

## Value

Invisible `NULL`; called for its side effect of defining the Python
classes once per session.
