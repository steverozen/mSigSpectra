# Filter, deduplicate, and check an annotated indel VCF

Helper used by
[`annot_vcf_to_83_catalog`](https://steverozen.github.io/mSigSpectra/reference/annot_vcf_to_83_catalog.md),
[`annot_vcf_to_89_catalog`](https://steverozen.github.io/mSigSpectra/reference/annot_vcf_to_89_catalog.md),
and
[`annot_vcf_to_476_catalog`](https://steverozen.github.io/mSigSpectra/reference/annot_vcf_to_476_catalog.md)
to perform shared preprocessing: rename `#CHROM` to `CHROM`, optionally
filter to PASS variants, remove repeated rows of one variant, and report
positions that have more than one distinct variant.

## Usage

``` r
quick_check_vcf(annot_vcf, FILTER_PASS = FALSE, do_message = FALSE)
```

## Arguments

- annot_vcf:

  A data frame with at least columns `CHROM` (or `#CHROM`), `POS`, and
  `ALT`. `REF` is used to tell variants apart when it is present, as it
  is in the output of
  [`annotate_id_vcf`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md).
  If `FILTER_PASS` is `TRUE`, a `FILTER` column is also required.

- FILTER_PASS:

  If `TRUE`, retain only rows where the `FILTER` column equals the
  literal string `"PASS"`, and warn if that keeps no rows at all. This
  is stricter than
  [`read_vcf`](https://steverozen.github.io/mSigSpectra/reference/read_vcf.md),
  whose `filter = TRUE` also accepts `"."` and `""`. Callers differ:
  Strelka and Mutect write `"PASS"`, while Freebayes and the PCAWG
  consensus pipeline write `"."`, so `TRUE` discards every row of a
  PCAWG VCF. Use `FALSE` when the variants have already been filtered,
  or when the caller does not use `"PASS"`.

- do_message:

  If `TRUE`, emit diagnostic messages showing row counts at each
  processing step.

## Value

A data frame with one row per distinct variant, with a `pos_id` column
(`CHROM` and `POS` joined by `"-"`) added.

## Details

A variant is identified by `CHROM`, `POS`, `REF` and `ALT`. Rows that
agree on all four are one variant and are counted once.
[`annotate_id_vcf`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
produces such rows when a variant is in more than one transcript.

Rows that share `CHROM` and `POS` but differ in `REF` or `ALT` are
different variants, and all of them are kept. A message lists the
positions. See the section "Two variants at one position" in
[`vcf_to_id_catalog`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_id_catalog.md).
Before version 0.1.4 this function kept one row per `CHROM` and `POS`,
so the second indel at a position was left out of the spectrum.
