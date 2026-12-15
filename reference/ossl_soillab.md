# Extract OSSL Level-1 soil lab data for a set of properties

Each property is read from one fixed OSSL column (`.ossl_l1_columns`),
so its units are known and match `ossl_l1_labels`.

## Usage

``` r
ossl_soillab(soillab_df, properties = ossl_l1_properties)
```

## Arguments

- soillab_df:

  Raw soillab data frame from ossl_load_raw("soillab")

- properties:

  Character vector of simplified property names (from
  ossl_l1_properties). Default: all.

## Value

Data frame with columns: id.layer_uuid_txt + one column per property
