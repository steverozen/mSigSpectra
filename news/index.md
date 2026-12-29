# Changelog

## mSigSpectra 0.1.4

### Bug fixes

- [`annot_vcf_to_476_catalog()`](https://steverozen.github.io/mSigSpectra/reference/annot_vcf_to_476_catalog.md),
  [`annot_vcf_to_89_catalog()`](https://steverozen.github.io/mSigSpectra/reference/annot_vcf_to_89_catalog.md)
  and
  [`annot_vcf_to_83_catalog()`](https://steverozen.github.io/mSigSpectra/reference/annot_vcf_to_83_catalog.md)
  no longer discard variants without saying so. Each tallied its class
  labels and then joined the tally against
  [`catalog_row_order()`](https://steverozen.github.io/mSigSpectra/reference/catalog_row_order.md).
  This kept only the canonical row labels, so mutation counts that did
  not have one of the canonical row labels were silently lost. The
  problem was concentrated in the multi-base repeat channels. The
  functions now stop, naming the offending mutation class labels, and
  distinguish two cases: strings written under the closed-interval
  convention, such as `"Del2:U1:R(5,9)"` where the row order has
  `"Del2:U1:R(5,)"`, which convert cleanly with
  [`change_476_type_ids_to_open_intervals()`](https://steverozen.github.io/mSigSpectra/reference/change_476_type_ids_to_open_intervals.md)
  or
  [`change_89_type_ids_to_open_intervals()`](https://steverozen.github.io/mSigSpectra/reference/change_89_type_ids_to_open_intervals.md);
  and strings that match no category under either convention, which
  cannot be categorized. An input holding both spellings of one class is
  reported separately, because converting it would merge the counts of
  the two mutational classes silently.

- The catalogs now count every variant when two variants are at one
  position. A variant is identified by `CHROM`, `POS`, `REF` and `ALT`,
  and only rows that agree on all four are counted once. Three cases
  changed:

  - Two indel rows with the same `CHROM` and `POS` but different `REF`.
    A VCF writes an indel in a repeat at the base to the left of the
    repeat, so a tract of 9 A can have a 1 bp insertion and a 1 bp
    deletion at one position in the same tumor. Previously only the
    first row was counted, with a warning that one `ALT` had been chosen
    arbitrarily. Now each is counted in its own category, and a message
    lists the positions.
  - Two indel rows with the same `CHROM`, `POS` and `REF` but different
    `ALT`, such as two different insertions. Previously
    [`check_and_remove_discarded_variants()`](https://steverozen.github.io/mSigSpectra/reference/check_and_remove_discarded_variants.md),
    which
    [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
    calls, discarded both.
  - One row that lists several `ALT` alleles separated by commas, such
    as `REF = "G"`, `ALT = "A,C"`.
    [`split_vcf()`](https://steverozen.github.io/mSigSpectra/reference/split_vcf.md)
    and
    [`check_and_remove_discarded_variants()`](https://steverozen.github.io/mSigSpectra/reference/check_and_remove_discarded_variants.md)
    now split it into one row per allele, with a message, so it gives
    the same catalog as the same alleles on separate rows. Previously
    the row was discarded. This applies to substitutions as well as
    indels.

  Two indels at one position are rare. In the 560 breast cancer genomes
  of Nik-Zainal et al. (2016, <https://doi.org/10.1038/nature17676>)
  there are 558 such positions among 369,102 annotated indels, in 13
  tumors, and 562 indels (0.15%) were not counted before this change. Of
  those, 554 were deletions, because that data set lists an insertion
  before a deletion at the same position. The new section “Two variants
  at one position” in
  [`?vcf_to_id_catalog`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_id_catalog.md)
  has the details.

- [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
  no longer stops with an error when it is given a plain data frame and
  has to discard a row.

- `gen_89_type_string()` now returns `"Del(C):R(6,)"` rather than
  `"Del(C):R(6,9)"` for a single-base C deletion in a repeat of 6 or
  more. Koh et al. spell this one class with a closed interval, but we
  decided this package and mSigPlot should standardize on the open
  convention to avoid having to add new mutational classes,
  e.g. `Del(C):R(10, )`.

- `gen_89_type_string()` raises an error for a single-base insertion of
  A or G, which must be reverse complemented to T or C first, as
  [`categorize_1_justified_indel()`](https://steverozen.github.io/mSigSpectra/reference/categorize_1_justified_indel.md)
  does. This branch held a
  [`browser()`](https://rdrr.io/r/base/browser.html) call, which does
  not stop a non-interactive run: execution fell through the whole
  if-chain and returned the final `"Del(3,):U(3,):R(3,)"`, classifying
  an insertion as a deletion. The branch is not reachable through
  [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md).

- Variants the categorizer could not classify, which carry a sentinel
  class string such as `"Context_too_short"`, are now excluded from a
  catalog with a message saying how many and which. Previously the join
  discarded them in silence.

- `utils` is declared in `Imports`. The namespace already imported
  [`head()`](https://rdrr.io/r/utils/head.html) and
  [`write.csv()`](https://rdrr.io/r/utils/write.table.html) from it.

### Backward compatibility

- New exported functions
  [`change_476_type_ids_to_closed_intervals()`](https://steverozen.github.io/mSigSpectra/reference/change_476_type_ids_to_closed_intervals.md)
  and
  [`change_89_type_ids_to_closed_intervals()`](https://steverozen.github.io/mSigSpectra/reference/change_89_type_ids_to_closed_intervals.md),
  the exact inverses of
  [`change_476_type_ids_to_open_intervals()`](https://steverozen.github.io/mSigSpectra/reference/change_476_type_ids_to_open_intervals.md)
  and
  [`change_89_type_ids_to_open_intervals()`](https://steverozen.github.io/mSigSpectra/reference/change_89_type_ids_to_open_intervals.md).
  They rewrite the canonical open-ended repeat bins, such as
  `"Del(C):R(6,)"` and `"Del2:U1:R(5,)"`, as the bounded spelling Koh et
  al. use and that catalogs built before 0.1.4 carry, so a current
  catalog can be lined up with stored or published numbers. Applied to
  `catalog_row_order()$ID476` the 476 version changes 23 of the 476
  names and reproduces the row names of `liu_et_al_476_spectra.tsv`
  exactly. Relabeling is one to one, so no count is merged or lost. The
  open-interval spelling remains canonical: it is what
  [`catalog_row_order()`](https://steverozen.github.io/mSigSpectra/reference/catalog_row_order.md)
  holds and what the catalog builders require.

- `gen_89_type_string()` takes `open_interval_format`, defaulting to
  `TRUE`, matching `gen_476_type_string()`. Note that neither function
  is exported and that
  [`categorize_1_justified_indel()`](https://steverozen.github.io/mSigSpectra/reference/categorize_1_justified_indel.md)
  calls both with the default, so annotating a VCF in the old convention
  is not supported. Use the `change_*_to_closed_intervals()` functions
  above to relabel output instead.

### Other changes

- `FILTER_PASS = TRUE` warns when it keeps no rows at all, listing the
  `FILTER` values that are present and suggesting the caller check
  whether the VCF uses that convention. Some VCFs write `"."` for every
  variant, so the setting returned an empty catalog for them. Its
  documentation now says that it tests for the literal `"PASS"`, which
  is stricter than
  [`read_vcf()`](https://steverozen.github.io/mSigSpectra/reference/read_vcf.md),
  whose `filter = TRUE` also accepts `"."` and `""`.

- New tests in `test_catalog_no_silent_drop.R` assert that a catalog’s
  total equals the number of variants it was given, that the three
  classifications of one sample have equal totals, and that every
  mutation class label the annotator emits is a row of the matching row
  order. Nothing in the suite checked a catalog total before, which is
  why the silent drop went unnoticed.

- The compiled routine is registered with `R_forceSymbols()`, which
  `R CMD check` in R-devel now asks for.
  [`.Call()`](https://rdrr.io/r/base/CallExternal.html) reaches it only
  through its registered symbol, as the package already did.

### New features and documentation

- New function
  [`build_one_file_rosetta()`](https://steverozen.github.io/mSigSpectra/reference/build_one_file_rosetta.md),
  which writes an xlsx “Rosetta stone” for one indel VCF: each indel
  class in the ID476, ID89 and ID83 schemes, the number of indels in it,
  and example indels in their sequence context. Needs the suggested
  package ‘openxlsx2’.
- New function
  [`add_dna_region()`](https://steverozen.github.io/mSigSpectra/reference/add_dna_region.md),
  which labels each variant genic (`"G"`) or intergenic (`"I"`) from
  `trans.strand`, as ICAMS does.
  [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
  does not call it.
- New example file `inst/extdata/annotated-ID-GRCh37/`
  `HepG2_Duo_100pM_2mth_cl2.annotated.indel.vcf.gz`: annotated indels
  from a HepG2 clone exposed to 100 pM duocarmycin SA for 2 months, used
  in the tests of
  [`build_one_file_rosetta()`](https://steverozen.github.io/mSigSpectra/reference/build_one_file_rosetta.md).
  The data are from Boot et al., 2020, “Characterization of
  colibactin-associated mutational signature in an Asian oral squamous
  cell carcinoma and in other mucosal tumor types”, *Genome Research*,
  <https://doi.org/10.1101/gr.255620.119> (sequencing reads in ENA,
  accession ERP116345).
- Documentation:
  - The Source section of `trans.ranges` now links the GENCODE release
    pages and names each annotation file, in place of direct links to
    the files on the EBI file server, which often failed the link check
    in `R CMD check`.
  - [`add_transcript_strand()`](https://steverozen.github.io/mSigSpectra/reference/add_transcript_strand.md),
    [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
    and
    [`annotate_sbs_or_dbs_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_sbs_or_dbs_vcf.md)
    now say that a variant in more than one transcript gets one row per
    transcript, so the annotated VCF can have more rows than the input.
    The vignette shows how to count variants rather than rows.
  - [`add_transcript_strand()`](https://steverozen.github.io/mSigSpectra/reference/add_transcript_strand.md)
    now says that only `POS` is tested against the transcripts, and
    describes two known problems for indels at transcript boundaries.
    The behavior is unchanged, and the same as in ICAMS. A fix is
    planned for the next release.
  - [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md),
    [`justify_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/justify_id_vcf.md)
    and the vignette now explain that the position of an indel in a
    repeat or microhomology is not well defined, and that
    left-justification gives each indel one canonical `POS` (the
    original position is `POS + pos_shift`).

## mSigSpectra 0.1.3

CRAN release: 2026-09-27

- Changes requested in the CRAN review of 0.1.2:
  - `License` field is now `GPL-3` and the redundant `LICENSE` file has
    been removed.
  - Acronyms (VCF, SBS, DBS, ID, PDF) are spelled out in DESCRIPTION and
    software names are single-quoted.
  - Added `\value` sections to the documentation of
    [`check_and_remove_discarded_variants()`](https://steverozen.github.io/mSigSpectra/reference/check_and_remove_discarded_variants.md),
    [`is_catalog()`](https://steverozen.github.io/mSigSpectra/reference/is_catalog.md),
    and
    [`subset_catalog()`](https://steverozen.github.io/mSigSpectra/reference/subset_catalog.md),
    and to all internal helper documentation.
  - [`quick_check_vcf()`](https://steverozen.github.io/mSigSpectra/reference/quick_check_vcf.md)
    no longer uses [`print()`](https://rdrr.io/r/base/print.html) to
    format the multiple-ALT warning.

## mSigSpectra 0.1.2

- Initial CRAN submission.
- Provides a four-step pipeline for building mutational-spectrum
  catalogs from VCF files:
  [`read_vcf()`](https://steverozen.github.io/mSigSpectra/reference/read_vcf.md),
  [`split_vcf()`](https://steverozen.github.io/mSigSpectra/reference/split_vcf.md),
  [`annotate_sbs_or_dbs_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_sbs_or_dbs_vcf.md)
  /
  [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md),
  and
  [`vcf_to_sbs_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_sbs_catalog.md)
  /
  [`vcf_to_dbs_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_dbs_catalog.md)
  /
  [`vcf_to_id_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_id_catalog.md).
- Supports SBS, DBS, and indel (ID) catalogs for GRCh37, GRCh38, and
  GRCm38 reference genomes or any BSgenome genome. Adds
  transcript-strand annotation where transcript-ranges info is
  available.
- Ships example Strelka and Mutect VCFs in `inst/extdata/` and a
  vignette demonstrating the full pipeline.
