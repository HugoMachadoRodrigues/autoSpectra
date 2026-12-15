# Parse SG parameter string of the form "SG(w,p)", "SG(w,p,d)", etc.

Parse SG parameter string of the form "SG(w,p)", "SG(w,p,d)", etc.

## Usage

``` r
parse_sg(st)
```

## Arguments

- st:

  Character string like "SG_SMOOTH(11,2)": window length, polynomial
  order and (optionally) derivative order

## Value

Named list with m (window length), p, d
