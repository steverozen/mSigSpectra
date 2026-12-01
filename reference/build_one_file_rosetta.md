# Build a one-file indel "Rosetta stone" Excel table

Reads a single annotated indel VCF (as written by
[`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md))
and writes an Excel workbook that links the `Koh_476`, `Koh_89`, and
`COSMIC_83` classifications, with example indels in sequence context for
each observed (`Koh_476`, `Koh_89`) pair. This is a single-file version
of the three-step pipeline that built Supplementary Table S1 of Liu et
al. (2026), with the steps combined into one function.

## Usage

``` r
build_one_file_rosetta(
  vcf_path,
  out_path = NULL,
  flank_5 = 5,
  flank_3 = 20,
  cap_9 = TRUE,
  show_details = FALSE,
  one_singletc = FALSE,
  n_examples = 20,
  sort_by_count = TRUE,
  pass_only = TRUE
)
```

## Arguments

- vcf_path:

  Path to one annotated indel VCF (may be gzipped). Must contain the
  columns `Koh_476`, `Koh_89`, `COSMIC_83`, and `long_visual`.

- out_path:

  Path of the `.xlsx` file to write. If `NULL`, no file is written and
  only the table is returned.

- flank_5:

  Number of bases to keep from the 5' flank in `long_visual`.

- flank_3:

  Number of bases to keep from the 3' flank in `long_visual`.

- cap_9:

  If `TRUE`, drop single-base C/T indel rows whose repeat count is 10 or
  more (no counterpart in the cap-9 ID476/ID89 mapping) and rewrite `R9`
  as `R(9,)`.

- show_details:

  If `TRUE`, include the annotation detail columns after "Indel in
  context".

- one_singletc:

  If `TRUE`, show 1 example per single-base C/T class instead of 5.

- n_examples:

  Maximum number of examples per (`Koh_476`, `Koh_89`) pair for classes
  other than single-base C/T indels.

- sort_by_count:

  If `TRUE`, order the (`Koh_476`, `Koh_89`) blocks by descending
  `n_indels` (the number of indels in the input VCF with that pair)
  instead of by the canonical ID476 row order (ties broken by that
  order). LibreOffice and Excel cannot sort a range containing merged
  cells, so this is the way to get a count-sorted table.

- pass_only:

  If `TRUE`, keep only indels whose `FILTER` value is `PASS` (or `.`,
  meaning no filters were applied). If the VCF has no `FILTER` column,
  all indels are kept and a message says so.

## Value

Invisibly, a `data.table` with the rows written to the workbook.
