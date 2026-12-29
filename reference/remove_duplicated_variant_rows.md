# Remove repeated rows of one variant

A variant is identified by `CHROM`, `POS`, `REF` and `ALT`. Rows that
agree on all four are one variant: one copy is kept and the others are
discarded.

## Usage

``` r
remove_duplicated_variant_rows(df, name_of_vcf = NULL)
```

## Value

A list with element `df` (the retained rows) and, only when rows were
removed, element `discarded.variants` (the removed rows with an added
character column `discarded.reason`).

## Details

Rows that share `CHROM`, `POS` and `REF` but differ in `ALT` are
different variants, for example two insertions at one position, and all
of them are kept. Before version 0.1.4 all of them were discarded.
