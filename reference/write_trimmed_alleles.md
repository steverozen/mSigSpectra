# Write trimmed alleles into rows of a VCF, by reference

Write trimmed alleles into rows of a VCF, by reference

## Usage

``` r
write_trimmed_alleles(out, idx, trimmed)
```

## Arguments

- out:

  A `data.table` with `REF` and `ALT` columns. It is changed in place.

- idx:

  Row numbers of `out`.

- trimmed:

  The return value of
  [`trim_shared_allele_bases()`](https://steverozen.github.io/mSigSpectra/reference/trim_shared_allele_bases.md)
  for those rows.

## Value

`out`, invisibly. `POS` is moved right by `trimmed$shift` and keeps its
class.
