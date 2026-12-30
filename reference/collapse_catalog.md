# Collapse a higher-resolution spectrum to a lower-resolution one

Supports:

- `SBS1536 -> SBS96`: collapse pentanucleotide → trinucleotide contexts.

- `SBS192 -> SBS96`: sum across the two transcript strands.

- `DBS144 -> DBS78`: sum across the two transcript strands.

## Usage

``` r
collapse_catalog(catalog, to = c("SBS96", "DBS78"))
```

## Arguments

- catalog:

  A matrix of spectra or signatures.

- to:

  Target spectrum type (`"SBS96"`, `"DBS78"`).

## Value

A new spectrum with the collapsed rows.
