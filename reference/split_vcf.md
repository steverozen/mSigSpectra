# Split a mixed-mutation VCF into SBS / DBS / ID sub-tables

Classifies each row by `REF`/`ALT` length alone:

- SBS (single base substitution): `nchar(REF) == 1 && nchar(ALT) == 1`

- DBS (double base substitution): `nchar(REF) == 2 && nchar(ALT) == 2`

- ID (indel): `nchar(REF) != nchar(ALT)`

- Other (e.g. 3+bp substitutions): discarded with a recorded reason.

## Usage

``` r
split_vcf(vcf, name_of_vcf = NULL)
```

## Arguments

- vcf:

  A VCF as a `data.frame`, a `data.table` or a tibble, with at least
  `REF` and `ALT` columns. It is converted to a `data.table`, and the
  table of the caller is not changed.

- name_of_vcf:

  Optional VCF name used in warning / error messages.

## Value

A list with elements

- `SBS`: `data.table` of SBS rows.

- `DBS`: `data.table` of DBS rows.

- `ID`: `data.table` of indel rows.

- `discarded`: `data.table` of rows that did not fit any of the above,
  with a `discarded.reason` column. It is **`NULL` when no rows were
  discarded**.

## Details

A row that lists more than one `ALT` allele, separated by commas
(`REF = "G"`, `ALT = "A,C"`), is first split into one row per allele,
with a message, and each allele is then classified on its own. The
result is the same as when the alleles are on separate rows. The other
columns are copied to each new row unchanged. Each allele of a split row
is rewritten without the bases that it shares with `REF`, because the
row has one `REF` for all its alleles: `REF = "GA"`, `ALT = "G,TA"`
becomes the deletion `GA` to `G` and the single base substitution `G` to
`T`, not a doublet substitution `GA` to `TA` (see
[`expand_multi_allele_rows()`](https://steverozen.github.io/mSigSpectra/reference/expand_multi_allele_rows.md)).
An allele of such a row that is not a nucleotide sequence, such as `*`,
is discarded with a recorded reason. Before version 0.1.4 a row with
several alleles was treated as an indel, because `REF` and `ALT` differ
in length, and
[`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
then discarded it.

A row with one allele can also be written with bases that `REF` and
`ALT` share, such as `REF = "CAA"`, `ALT = "CA"` or `REF = "TA"`,
`ALT = "TT"`. It is rewritten in the same way, with a message, when that
makes it a single base substitution, a doublet substitution or a plain
indel, and is then classified by its shortest form: `CA` to `C` is an
indel, and `A` to `T` is an SBS, not a DBS. Before version 0.1.4 `TA` to
`TT` was classified as a DBS.

This is **caller-agnostic**. In particular, mSigSpectra does *not* merge
adjacent SBSs into DBSs based on VAF similarity (which ICAMS did via
`SplitOneVCF` for Strelka-style VCFs). Users who want that behavior
should apply it as a post-processing step with their own VAF column.

Some variant callers write a doublet substitution as two single base
substitutions at adjacent positions. Each is then counted as two SBSs,
and the DBS table is empty. When the VCF has SBSs at adjacent positions
and no DBS row, `split_vcf()` gives a message with the number of such
pairs. It needs the columns `CHROM` and `POS` for this, and it does not
change the rows. Two SBSs at adjacent positions can also be two separate
mutations, so the message is a hint to look at the caller, not a count
of doublets.
