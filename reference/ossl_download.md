# Download all three OSSL components (VisNIR, MIR, soillab)

Download all three OSSL components (VisNIR, MIR, soillab)

## Usage

``` r
ossl_download(
  cache_dir,
  force = FALSE,
  components = c("visnir", "mir", "soillab")
)
```

## Arguments

- cache_dir:

  Directory where the files are written. There is no default: pass
  [`ossl_cache_dir()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/ossl_cache_dir.md)
  to use the package's cache, which the other OSSL functions read by
  default.

- force:

  Re-download even if files already exist

- components:

  Which components to download (default: all three)

## Value

Invisible named list of file paths
