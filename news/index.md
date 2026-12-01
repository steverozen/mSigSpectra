# Changelog

## mSigSpectra (development version)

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
