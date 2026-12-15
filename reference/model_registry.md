# Official autoSpectra model family registry

Four model families trained on the full OSSL v1.2 corpus. Two model
types per spectral domain:

- soilVAE (masked; accepts partial spectral coverage)

- Cubist + PCA(120) (Safanelli 2025 replication) - benchmark models

## Usage

``` r
model_registry
```

## Format

A named list of model family definitions.

## Details

All families share the same OSSL spectral grids: VisNIR: 350-2500 nm at
2 nm MIR : 600-4000 cm-1 at 2 cm-1

## Examples

``` r
names(model_registry)
#>  [1] "OSSL_VisNIR"              "OSSL_MIR"                
#>  [3] "OSSL_VisNIR_Cubist"       "OSSL_VisNIR_PCAVAE"      
#>  [5] "OSSL_MIR_PCAVAE"          "OSSL_NeoSpectra_Cubist"  
#>  [7] "OSSL_NeoSpectra_PCAVAE"   "OSSL_MIR_Cubist"         
#>  [9] "KSSL_VisNIR_Cubist"       "KSSL_MIR_Cubist"         
#> [11] "KSSL_VisNIR_PCAVAE"       "KSSL_MIR_PCAVAE"         
#> [13] "OSSL_VisNIR_PCAVAE_800"   "OSSL_VisNIR_PCAVAE_1000" 
#> [15] "OSSL_VisNIR_PCAVAE_1350"  "OSSL_MIR_PCAVAE_700_3800"
```
