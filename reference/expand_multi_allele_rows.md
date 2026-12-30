# Split VCF rows that list more than one ALT allele

A VCF can write two or more alternative alleles at one position on one
row, separated by commas in `ALT` (`REF = "G"`, `ALT = "A,C"`), or on
one row per allele. Both describe the same calls. This function turns
the first form into the second, so that the rest of the package sees one
allele per row and both forms give the same spectra.

## Usage

``` r
expand_multi_allele_rows(vcf, name_of_vcf = NULL)
```

## Arguments

- vcf:

  A VCF as a data.frame / data.table with `REF` and `ALT` columns, and a
  `POS` column if an allele has to be moved.

- name_of_vcf:

  Optional name, used in the message.

## Value

A list with element `df`, a `data.table` with one ALT allele per row,
each allele of a split row written without the bases it shares with
`REF`, each padded row rewritten as described above, and, only when an
allele was removed, element `discarded.variants`, a `data.table` of the
removed rows with an added character column `discarded.reason`.

## Details

The new rows take the place of the row they came from, in the order in
which the alleles were listed. The other columns are copied to each new
row unchanged, so a per-allele field in `INFO` or in a sample column
still lists all the alleles.

A row with several alleles has one `REF` for all of them, long enough
for its longest deletion. A shorter deletion, an insertion or a
substitution on the same row therefore ends with bases that it shares
with `REF`. For example, in `REF = "GCCCTCTC"`, `ALT = "GCTCTC,G"` the
second allele deletes 7 bases and the first deletes only 2 (`GCC` to
`G`). Each allele of a split row is therefore rewritten as it would be
on a row of its own: the bases that `REF` and `ALT` share at the end are
removed, then the bases that they share at the start, with `POS` moved
right by the number of bases removed at the start. At least one base is
kept in `REF` and in `ALT`, so an indel keeps the base before it. The
row above becomes `GCC` to `G` and `GCCCTCTC` to `G`, both at the
original `POS`. Without this,
[`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
would reject the first allele, and
[`split_vcf()`](https://steverozen.github.io/mSigSpectra/reference/split_vcf.md)
would classify `REF = "GA"`, `ALT = "TA"` from the row `REF = "GA"`,
`ALT = "G,TA"` as a doublet substitution although it is the single base
substitution G to T.

A row that lists one allele can also be written with bases that `REF`
and `ALT` share. Platypus, for example, writes the deletion of one A as
`REF = "CAA"`, `ALT = "CA"`. Such a row is rewritten in the same way
when that makes it a single base substitution, a doublet substitution,
or an insertion or deletion whose shorter allele is the one base before
it (`CAA` to `CA` becomes `CA` to `C`, and `CA` to `CT` becomes `A` to
`T` one position to the right), with a message. A row that does not
become one of these, such as the deletion with an insertion `ATC` to
`ATTTT`, is left as it was written.

An allele of a multi-allele row that is not a nucleotide sequence, such
as `*` (a deletion that spans the position) or a symbolic allele such as
`<DEL>`, is not a mutation that the package can classify. It is removed
and returned in `discarded.variants`.
