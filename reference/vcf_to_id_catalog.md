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

  Optional BSgenome object or alias; recorded on the output catalog.

- region:

  One of `"genome"`, `"exome"`, `"transcript"`, `"unknown"`.

- sample_name:

  Column name for the single-sample catalog matrix.

- FILTER_PASS:

  If `TRUE`, retain only rows where the VCF `FILTER` column is `"PASS"`.

- clip_le_9:

  If `TRUE`, drop variants with repeat count `R > 9`, approximating
  PCAWG indel calling.

## Value

A single-column numeric matrix with catalog attributes (see
[`as_catalog()`](https://steverozen.github.io/mSigSpectra/reference/as_catalog.md)).

## Two variants at one position

A VCF writes an indel in a repeat at the base to the left of the repeat.
Two different indels in one repeat tract therefore have the same `CHROM`
and `POS`. For example, a tract of 9 A can have a 1 bp insertion
(`REF = "G"`, `ALT = "GA"`) and a 1 bp deletion (`REF = "GA"`,
`ALT = "G"`) in the same tumor, and both are written at the G before the
tract. Two deletions of different lengths, or two different insertions,
can share a position in the same way.

These are different mutations, and each one is counted, in its own
category. A variant is identified by `CHROM`, `POS`, `REF` and `ALT`.
Only rows that agree on all four are one variant and are counted once,
as happens when
[`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
gives a variant one row per transcript. A message lists the positions
that have more than one distinct variant.

The two variants can also be on one row, with the alleles separated by
commas in `ALT` (`REF = "G"`, `ALT = "GC,GT"`).
[`split_vcf()`](https://steverozen.github.io/mSigSpectra/reference/split_vcf.md)
and
[`check_and_remove_discarded_variants()`](https://steverozen.github.io/mSigSpectra/reference/check_and_remove_discarded_variants.md),
which
[`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
calls, split such a row into one row per allele, so both ways of writing
the two variants give the same catalog.

The package cannot tell whether two indels at one position are two
alleles in the tumor or one event that the variant caller reported in
two ways. That would need the read support, which is not in `REF` and
`ALT`. It counts what the caller reported.

Two indels at one position are rare. In the 560 breast cancer genomes of
Nik-Zainal et al. (2016) there were 558 such positions among 369,102
annotated indels (0.15%). They were in 13 of the 560 tumors, and 262 of
them were in one tumor. At 546 of the positions the two indels were an
insertion and a deletion, at 8 they were two deletions, and at 4 they
were two insertions. None of the positions had more than two indels.

Substitutions are treated in the same way.
[`vcf_to_sbs_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_sbs_catalog.md)
and
[`vcf_to_dbs_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_dbs_catalog.md)
count two different substitutions at one position as two mutations,
whether they were on two rows or on one row that
[`split_vcf()`](https://steverozen.github.io/mSigSpectra/reference/split_vcf.md)
split.

Before version 0.1.4 three things were different. Of two indels at one
position with different `REF`, only the first row was counted. Two
indels at one position with the same `REF` were both discarded. A row
with several `ALT` alleles was discarded. In the 560 breast cancer
genomes, 562 of the 369,102 indels were not counted for the first two
reasons.

## References

Nik-Zainal S, et al. (2016). Landscape of somatic mutations in 560
breast cancer whole-genome sequences. *Nature* 534, 47-54.
[doi:10.1038/nature17676](https://doi.org/10.1038/nature17676) .
