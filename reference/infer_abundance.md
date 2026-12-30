# Infer k-mer abundance from attributes

Looks up the appropriate entry of `all.abundance` keyed on `ref_genome`
and `region`. Returns `NULL` if no entry is found, if the matrix holds
signatures or densities with a flat abundance, or if its type is
COMPOSITE (which has no meaningful abundance).

## Usage

``` r
infer_abundance(x, ref_genome, region, counts_or_density)
```

## Value

A named integer vector of k-mer counts (the abundance for the spectrum's
context size), or `NULL` if no abundance applies.
