# Annotate a VCF data frame with transcript strand information

For each variant, finds the transcripts in `trans_ranges` that contain
its `POS`, via
[`GenomicRanges::findOverlaps()`](https://rdrr.io/pkg/IRanges/man/findOverlaps-methods.html)
with `type = "within"`, and appends columns `trans.start.pos`,
`trans.end.pos`, `trans.strand`, `trans.Ensembl.gene.ID`,
`trans.gene.symbol`, plus `bothstrand` (TRUE if the variant falls in
transcripts on both strands) and `count` (number of transcripts the
variant falls in).

## Usage

``` r
add_transcript_strand(df, ref_genome, trans_ranges = NULL, name_of_vcf = NULL)
```

## Arguments

- df:

  A VCF as a data frame / data.table with columns `CHROM`, `POS`, `ALT`.

- ref_genome:

  A BSgenome object or a character identifier accepted by
  [`normalize_genome_arg()`](https://steverozen.github.io/mSigSpectra/reference/normalize_genome_arg.md).

- trans_ranges:

  Optional `data.table` of transcript ranges with columns `chrom`,
  `start`, `end`, `strand`, `Ensembl.gene.ID`, `gene.symbol`. If `NULL`,
  the shipped table for `ref_genome` is used.

- name_of_vcf:

  Optional VCF name used in warning/error messages.

## Value

A `data.table` with the annotation columns added, with one row per
transcript a variant falls in (see Details). A variant outside any
transcript keeps one row, with `NA` in the transcript columns and
`bothstrand` FALSE.

## Details

**A variant in more than one transcript gets one row per transcript**,
so the output can have more rows than `df`. The rows of one variant
differ only in the transcript columns, and each has its own transcript's
strand in `trans.strand`. So a variant with `bothstrand` TRUE has some
rows with `trans.strand` `"+"` and some with `"-"`. Count variants on
unique `CHROM`, `POS`, `REF` and `ALT`, not on rows. The catalog
builders
([`vcf_to_sbs_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_sbs_catalog.md),
[`vcf_to_dbs_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_dbs_catalog.md)
and
[`vcf_to_id_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_id_catalog.md))
remove these duplicates before counting, and leave variants with
`bothstrand` TRUE out of the stranded catalogs.

Only `POS` is matched against the transcripts: a variant is in a
transcript if and only if `POS` is between the transcript's start and
end (inclusive, in genomic coordinates, so the transcript's strand does
not matter). The other bases of the variant are not considered. For an
indel, `POS` is the base before the inserted or deleted bases (the
"context base" of the VCF), which is not itself mutated. So, for a
deletion that crosses a transcript boundary:

- If `POS` is in the transcript, the deletion is in the transcript, even
  if all the deleted bases are outside it (`POS` is the transcript's
  last base).

- If `POS` is outside the transcript, the deletion is not in the
  transcript, even if all the deleted bases are inside it (`POS` is the
  base before the transcript's first base).

Both cases are known problems: the result should depend on the inserted
or deleted bases, not on the context base, so the first case should not
count as in the transcript and the second should. Also,
[`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
calls this after left-aligning each indel, so `POS` is the context base
of the left-aligned indel, and left-alignment can move `POS` across a
transcript boundary. ICAMS has the same behavior. It is kept in this
version for consistency and will be fixed in a later release.

If `trans_ranges` is `NULL` and no shipped table is available for the
given `ref_genome`, returns `df` as a `data.table` unchanged (no strand
columns added). If `df` has zero rows, it is returned unchanged.
