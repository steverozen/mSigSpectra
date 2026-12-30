# Label each variant as genic or intergenic

Port of the `dna.region` column that ICAMS computes in
`CreateOneColIDMatrix()`. A variant is genic (`"G"`) if it falls within
a transcript, that is, if `trans.strand` is `"+"` or `"-"`, and
intergenic (`"I"`) otherwise. A variant within transcripts on both
strands is genic.

## Usage

``` r
add_dna_region(vcf)
```

## Arguments

- vcf:

  A `data.frame`, a `data.table` or a tibble annotated by
  [`add_transcript_strand()`](https://steverozen.github.io/mSigSpectra/reference/add_transcript_strand.md),
  so that it has a `trans.strand` column. It is converted to a
  `data.table`, and the table of the caller is not changed.

## Value

`vcf` as a `data.table` with a `dna.region` column added at the end. If
`vcf` has no `trans.strand` column, it is returned unchanged with a
message, because genic and intergenic cannot be told apart.
