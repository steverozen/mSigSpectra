# Split VCF rows that list more than one ALT allele

A VCF can write two or more alternative alleles at one position on one
row, separated by commas in `ALT` (`REF = "G"`, `ALT = "A,C"`), or on
one row per allele. Both describe the same calls. This function turns
the first form into the second, so that the rest of the package sees one
allele per row and both forms give the same catalogs.

## Usage

``` r
expand_multi_allele_rows(vcf, name_of_vcf = NULL)
```

## Arguments

- vcf:

  A VCF as a data.frame / data.table with an `ALT` column.

- name_of_vcf:

  Optional name, used in the message.

## Value

A list with element `df`, a `data.table` with one ALT allele per row,
and, only when an allele was removed, element `discarded.variants`, a
`data.table` of the removed rows with an added character column
`discarded.reason`.

## Details

The new rows take the place of the row they came from, in the order in
which the alleles were listed. The other columns are copied to each new
row unchanged, so a per-allele field in `INFO` or in a sample column
still lists all the alleles.

An allele of a multi-allele row that is not a nucleotide sequence, such
as `*` (a deletion that spans the position) or a symbolic allele such as
`<DEL>`, is not a mutation that the package can classify. It is removed
and returned in `discarded.variants`.
