# Convert an annotated indel VCF to a Koh 476-category spectrum

Take an annotated indel VCF data frame (with columns `Koh_476` and `R`
as produced by indel classification functions) and produce a
single-column data frame of mutation counts in the 476-category Koh
classification scheme.

## Usage

``` r
annot_vcf_to_476_catalog(
  annot_vcf,
  sample_id = "no_sample_id_provided",
  FILTER_PASS = TRUE,
  do_message = FALSE,
  clip_le_9 = TRUE
)
```

## Arguments

- annot_vcf:

  A `data.frame`, a `data.table` or a tibble (the table of the caller is
  not changed) with at least columns `CHROM`, `POS`, `ALT`, `Koh_476`,
  and `R` (repeat count). `REF` is used to tell variants apart when it
  is present. If `FILTER_PASS` is `TRUE`, a `FILTER` column is also
  required.

- sample_id:

  A character string used as the column name in the returned data frame.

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

- clip_le_9:

  Only keep variants with "R" \<= 9, to approximate PCAWG indel calling.
  `R` is the column of that name in the annotated VCF, the number of
  copies of the shortest repeat unit. The row names are the same for
  both values. With `TRUE`, a row whose repeat count is open-ended, such
  as `Del(C):R(6,)` or `DEL:C:1:5+`, therefore holds only the indels in
  repeats of up to 9 units. A few other rows lose indels too, mostly in
  the COSMIC_83 scheme, whose row names count copies of the whole
  deleted or inserted sequence: a deletion of `AA` from a run of ten
  `A`s is in the row `DEL:repeats:2:4` and has `R = 10`. The spectrum
  does not record which value was used, so it is up to the user to keep
  track of it, and of other clipping applied to the VCF beforehand.

## Value

A single-column data frame with 476 rows (one per Koh category) and
integer mutation counts. Row names are the Koh 476 category strings; the
column name is `sample_id`.

Two attributes record what the spectrum excluded: `n_uncategorized`, the
number of variants dropped because the categorizer could not classify
them, and `uncategorized_types`, the distinct sentinel class strings
they carried, such as `"Context_too_short"`. Both are set on every
return value, so a cohort build can total the discards per sample rather
than reading [`message`](https://rdrr.io/r/base/message.html) output.

## Details

The function:

1.  Optionally filters to PASS variants.

2.  Counts each variant once. A variant is identified by `CHROM`, `POS`,
    `REF` and `ALT`, so two different indels at one position are both
    counted, and a message lists such positions. See the section "Two
    variants at one position" in
    [`vcf_to_id_catalog`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_id_catalog.md).

3.  Checks that every `Koh_476` class string is one of
    `catalog_row_order()$ID476`, and stops if not. Annotation produced
    by older code, or under the closed-interval convention (`"R(5,9)"`
    rather than `"R(5,)"`), fails here. Convert it with
    [`change_476_type_ids_to_open_intervals`](https://steverozen.github.io/mSigSpectra/reference/change_476_type_ids_to_open_intervals.md),
    or re-annotate the VCF.

4.  Tallies counts per Koh 476 category and returns a data frame with
    one row per category (using `catalog_row_order()$ID476`).
