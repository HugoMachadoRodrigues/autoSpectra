# Group label per OSSL row: rows that are the same physical sample

LUCAS revisited the same points in 2009 and 2015; OSSL keeps both visits
as separate rows whose `id.scan_local_c` is `"<year>.<point id>"`. Those
visits share a group. Every other row is its own group.

## Usage

``` r
.ossl_sample_groups(joined_df)
```

## Arguments

- joined_df:

  Data frame from
  [`ossl_prepare()`](https://HugoMachadoRodrigues.github.io/autoSpectra/reference/ossl_prepare.md)

## Value

Character vector, one label per row
