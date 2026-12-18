# Audit one extracted artefact file

Audit one extracted artefact file

## Usage

``` r
.audit_one_file(path, rel, max_dim = .AUDIT_MAX_DIM)
```

## Value

A character vector of findings, one string per problem found in the file
(prefixed with `rel`); `character(0)` when the file passes.
