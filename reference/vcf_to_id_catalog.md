# Build an ID (indel) mutational-spectrum catalog from an annotated ID VCF

Turns an indel-annotated VCF (with `COSMIC_83` / `Koh_89` / `Koh_476`
columns as produced by
[`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md))
into a count matrix for the requested ID classification scheme.

## Usage

``` r
vcf_to_id_catalog(
  annotated_vcf,
  type = c("ID83", "ID89", "ID476"),
  ref_genome = NULL,
  region = "unknown",
  sample_name = "count",
  FILTER_PASS = TRUE,
  clip_le_9 = TRUE
)
```

## Arguments

- annotated_vcf:

  An ID VCF annotated by
  [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md).
  May be the bare annotated `data.table` or the full
  `list(annotated.vcf, discarded.variants)` returned by the annotator.
  Must contain the categorization column corresponding to `type`.

- type:

  One of `"ID83"`, `"ID89"`, `"ID476"`.

- ref_genome:

  Optional BSgenome object or alias; recorded on the output spectrum.

- region:

  One of `"genome"`, `"exome"`, `"transcript"`, `"unknown"`.

- sample_name:

  Column name for the single-sample spectrum matrix.

- FILTER_PASS:

  If `TRUE`, retain only rows where the VCF `FILTER` column is `"PASS"`.

- clip_le_9:

  If `TRUE`, drop variants with repeat count `R > 9`, approximating
  PCAWG indel calling. `R` is the column of that name in the annotated
  VCF, the number of copies of the shortest repeat unit. The row names
  are the same for both values. With `TRUE`, a row whose repeat count is
  open-ended, such as `Del(C):R(6,)` or `DEL:C:1:5+`, therefore holds
  only the indels in repeats of up to 9 units. A few other rows lose
  indels too, mostly in the COSMIC_83 scheme, whose row names count
  copies of the whole deleted or inserted sequence: a deletion of `AA`
  from a run of ten `A`s is in the row `DEL:repeats:2:4` and has
  `R = 10`. The spectrum does not record which value was used, so it is
  up to the user to keep track of it, and of other clipping applied to
  the VCF beforehand.

## Value

A single-column numeric matrix with spectrum attributes (see
[`as_catalog()`](https://steverozen.github.io/mSigSpectra/reference/as_catalog.md)).

Two more attributes record what the spectrum left out:
`n_uncategorized`, the number of variants that were left out because the
classifier could not classify them, and `uncategorized_types`, the
distinct labels of those variants, such as `"Context_too_short"` or
`"Cannot categorize indel followed by N"`. Both are set on every return
value (`0L` and `character(0)` when nothing was left out), so the
left-out variants can be totaled per sample without reading the
messages. They are the attributes that
[`annot_vcf_to_83_catalog()`](https://steverozen.github.io/mSigSpectra/reference/annot_vcf_to_83_catalog.md),
[`annot_vcf_to_89_catalog()`](https://steverozen.github.io/mSigSpectra/reference/annot_vcf_to_89_catalog.md)
and
[`annot_vcf_to_476_catalog()`](https://steverozen.github.io/mSigSpectra/reference/annot_vcf_to_476_catalog.md)
set. Variants removed by `FILTER_PASS` or by `clip_le_9` are not in this
number.
[`cbind_catalogs()`](https://steverozen.github.io/mSigSpectra/reference/cbind_catalogs.md),
[`subset_catalog()`](https://steverozen.github.io/mSigSpectra/reference/subset_catalog.md)
and
[`transform_catalog()`](https://steverozen.github.io/mSigSpectra/reference/transform_catalog.md)
do not carry the two attributes over, so read them before combining
spectra.

## Two variants at one position

A VCF writes an indel in a repeat at the base to the left of the repeat.
Two different indels in one repeat tract therefore have the same `CHROM`
and `POS`. The three kinds are shown here with rows from the 560 breast
cancer genomes of Nik-Zainal et al. (2016). Positions are in GRCh37, and
the base in square brackets is the base at `POS`.

- **An insertion and a deletion next to each other.** Tumor PD23564a has
  two rows at 1:63691439, the G before a run of 9 A
  (`CCAGAAAA[G]AAAAAAAAATGGGG`). The row `REF = "G"`, `ALT = "GA"` adds
  an A to the run (`INS:T:1:5+`), and the row `REF = "GA"`, `ALT = "G"`
  removes one (`DEL:T:1:5+`).

- **Two deletions.** The same tumor has two rows at 3:53050172
  (`GGACAAAG[T]GAAAAAAAAAAACAAAA`). The row `REF = "TG"`, `ALT = "T"`
  deletes the G (`DEL:C:1:0`), and the row `REF = "TGA"`, `ALT = "T"`
  deletes GA (`DEL:repeats:2:0`).

- **Two insertions.** Tumor PD10011a has two rows at 7:122618109
  (`TACCTAAT[G]TAAATGATGA`), both with `REF = "G"`. `ALT = "GC"` inserts
  a C (`INS:C:1:0`) and `ALT = "GT"` inserts a T (`INS:T:1:1`). Tumors
  PD13602a and PD8660a2 have the same two rows.

These are different mutations, and each one is counted, in its own
category. A variant is identified by `CHROM`, `POS`, `REF` and `ALT`.
Only rows that agree on all four are one variant and are counted once,
as happens when
[`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
gives a variant one row per transcript. A message lists the positions
that have more than one distinct variant.

The package cannot tell whether two indels at one position are two
alleles in the tumor or one event that the variant caller reported in
two ways. That would need the read support, which is not in `REF` and
`ALT`. It counts what the caller reported. The two insertions at
7:122618109, reported in three tumors, show why this cannot be decided
from the rows alone.

## Several ALT alleles on one row

The two variants can also be on one row, with the alleles separated by
commas in `ALT`, as in `REF = "G"`, `ALT = "GC,GT"` for the two
insertions above.
[`split_vcf()`](https://steverozen.github.io/mSigSpectra/reference/split_vcf.md)
and
[`check_and_remove_discarded_variants()`](https://steverozen.github.io/mSigSpectra/reference/check_and_remove_discarded_variants.md),
which
[`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
calls, split such a row into one row per allele, so both ways of writing
the two variants give the same spectrum.

A row with several alleles has one `REF` for all of them, long enough
for its longest deletion. A shorter deletion or an insertion on the same
row therefore ends with bases that it shares with `REF`. Written on one
row, the two deletions at 3:53050172 above would be `REF = "TGA"`,
`ALT = "TA,T"`, where `TGA` to `TA` is the deletion of the G. Each
allele of a split row is rewritten as it would be on a row of its own,
here as `REF = "TG"`, `ALT = "T"`, by removing the bases that `REF` and
`ALT` share at the end and then at the start. See
[`expand_multi_allele_rows()`](https://steverozen.github.io/mSigSpectra/reference/expand_multi_allele_rows.md).

A row with one allele that is written with such shared bases, as
Platypus writes many of its indels, is rewritten in the same way when
that makes it a plain indel.

Whether a data set uses one row or two depends on the variant caller.
The 560 breast cancer genomes and the consensus calls of the Pan-Cancer
Analysis of Whole Genomes (PCAWG) Consortium (2020) use one row per
allele and have no row with several alleles. In the whole genome
sequences of metastatic tumors of the Hartwig Medical Foundation
(Priestley et al. 2019) it is the other way round. In 300 of those
tumors, 714 of 11,264,425 rows listed two or three alleles (564 rows of
indels and 150 rows of substitutions), and none of the tumors had two
indel rows at one position.

## How often two variants are at one position

Two indels at one position are rare. In the 560 breast cancer genomes
there were 558 such positions among 369,342 annotated indels (0.15%).
They were in 13 of the 560 tumors, and 262 of them were in one tumor. At
546 of the positions the two indels were an insertion and a deletion, at
8 they were two deletions, and at 4 they were two insertions. At 522 of
the 546, the two were a 1 bp insertion and a 1 bp deletion of the same
base in a run of 6 or more of that base, as in the first example. None
of the positions had more than two indels.

In the PCAWG consensus indel calls of 2,783 tumors there were 7,502 such
positions among 3,965,248 annotated indels (0.19%), in 172 tumors. At
6,005 of them the two indels were an insertion and a deletion, at 1,082
two insertions and at 394 two deletions. 21 positions had three indels.

Substitutions are treated in the same way.
[`vcf_to_sbs_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_sbs_catalog.md)
and
[`vcf_to_dbs_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_dbs_catalog.md)
count two different substitutions at one position as two mutations,
whether they were on two rows or on one row that
[`split_vcf()`](https://steverozen.github.io/mSigSpectra/reference/split_vcf.md)
split. They are much rarer than two indels at one position. See the
section "Two substitutions at one position" in
[`vcf_to_sbs_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_sbs_catalog.md).

Before version 0.1.4 three things were different. Of two indels at one
position with different `REF`, only the first row was counted. Two
indels at one position with the same `REF` were both discarded. A row
with several `ALT` alleles was discarded. In the 560 breast cancer
genomes, 562 of the 369,342 indels were not counted for the first two
reasons.

## Complex indels

Complex indels are not counted. A row that deletes and inserts bases at
once, such as `REF = "CTC"`, `ALT = "TA"`, is removed by
[`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
and returned in `discarded.variants`. The `Complex` row of an ID89
spectrum and the five `Complex` rows of an ID476 spectrum,
`Complex(0,1)` to `Complex(21,)`, are therefore always 0. A 0 in one of
these rows does not mean that the tumor has no complex indel. To count
complex indels, tally the rows of `discarded.variants` whose
`discarded.reason` starts with `Complex indel`.

## When the three schemes count different indels

The ID83, ID89 and ID476 spectra of one tumor normally have the same
total. One kind of indel is an exception. The ID89 and ID476 classifiers
of a single-base indel use the reference base before the repeat run that
the indel is in and the reference base after that run, as in the ID476
class `A[Del(T):R3]G`. When one of those two bases is not A, C, G or T,
as next to a gap in the genome assembly,
[`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
writes a label that starts with `Cannot categorize indel preceded by` or
`Cannot categorize indel followed by` in `Koh_89` and `Koh_476`, and the
indel is left out of the ID89 and ID476 spectra, with a message. The
ID83 class does not use those bases, so the indel is counted in the ID83
spectrum. The ID83 total is then higher than the other two.

This is rare. In one set of 1,063 whole genomes aligned to GRCh38 it
affected 11 of 32 million indels, one in each of 11 genomes. The PCAWG
consensus indel calls have no such indel.

An indel labeled `Context_too_short` is left out of all three spectra,
so it does not make the totals differ.

## References

Nik-Zainal S, et al. (2016). Landscape of somatic mutations in 560
breast cancer whole-genome sequences. *Nature* 534, 47-54.
[doi:10.1038/nature17676](https://doi.org/10.1038/nature17676) .

The ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium (2020).
Pan-cancer analysis of whole genomes. *Nature* 578, 82-93.
[doi:10.1038/s41586-020-1969-6](https://doi.org/10.1038/s41586-020-1969-6)
.

Priestley P, et al. (2019). Pan-cancer whole-genome analyses of
metastatic solid tumours. *Nature* 575, 210-216.
[doi:10.1038/s41586-019-1689-y](https://doi.org/10.1038/s41586-019-1689-y)
.
