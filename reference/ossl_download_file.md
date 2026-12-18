# Download one OSSL component file to the cache directory

Downloads from the official OSSL distribution bucket documented at
<https://docs.soilspectroscopy.org/db-access.html>. autoSpectra never
bundles or re-hosts OSSL data — each user fetches it from the official
source into their own local cache.

## Usage

``` r
ossl_download_file(
  component = c("visnir", "mir", "soillab", "neospectra_nir", "neospectra_soillab",
    "neospectra_soilsite"),
  cache_dir,
  force = FALSE
)
```

## Arguments

- component:

  One of "visnir", "mir", "soillab", or the NeoSpectra library files
  "neospectra_nir", "neospectra_soillab", "neospectra_soilsite"

- cache_dir:

  Directory where the file is written. There is no default: pass
  [`ossl_cache_dir()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/ossl_cache_dir.md)
  to use the package's cache, which the other OSSL functions read by
  default.

- force:

  Re-download even if a valid file already exists

## Value

Invisible path to the downloaded file

## Details

The file is written to a temporary path and only moved into place once
the HTTP status and the gzip stream both check out, so an interrupted
download can never masquerade as a valid cache entry.
