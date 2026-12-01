# mSigSpectra (development version)

* New function `build_one_file_rosetta()`, which writes an xlsx "Rosetta
  stone" for one indel VCF: each indel class in the ID476, ID89 and ID83
  schemes, the number of indels in it, and example indels in their
  sequence context. Needs the suggested package 'openxlsx2'.
* New function `add_dna_region()`, which labels each variant genic (`"G"`)
  or intergenic (`"I"`) from `trans.strand`, as ICAMS does.
  `annotate_id_vcf()` does not call it.
* New example file `inst/extdata/annotated-ID-GRCh37/`
  `HepG2_Duo_100pM_2mth_cl2.annotated.indel.vcf.gz`: annotated indels from
  a HepG2 clone exposed to 100 pM duocarmycin SA for 2 months, used in the
  tests of `build_one_file_rosetta()`. The data are from Boot et al., 2020,
  "Characterization of colibactin-associated mutational signature in an
  Asian oral squamous cell carcinoma and in other mucosal tumor types",
  *Genome Research*, <https://doi.org/10.1101/gr.255620.119> (sequencing
  reads in ENA, accession ERP116345).
* Documentation:
  * `add_transcript_strand()`, `annotate_id_vcf()` and
    `annotate_sbs_or_dbs_vcf()` now say that a variant in more than one
    transcript gets one row per transcript, so the annotated VCF can have
    more rows than the input. The vignette shows how to count variants
    rather than rows.
  * `add_transcript_strand()` now says that only `POS` is tested against
    the transcripts, and describes two known problems for indels at
    transcript boundaries. The behavior is unchanged, and the same as in
    ICAMS. A fix is planned for the next release.
  * `annotate_id_vcf()`, `justify_id_vcf()` and the vignette now explain
    that the position of an indel in a repeat or microhomology is not
    well defined, and that left-justification gives each indel one
    canonical `POS` (the original position is `POS + pos_shift`).

# mSigSpectra 0.1.3

* Changes requested in the CRAN review of 0.1.2:
  * `License` field is now `GPL-3` and the redundant `LICENSE` file
    has been removed.
  * Acronyms (VCF, SBS, DBS, ID, PDF) are spelled out in DESCRIPTION
    and software names are single-quoted.
  * Added `\value` sections to the documentation of
    `check_and_remove_discarded_variants()`, `is_catalog()`, and
    `subset_catalog()`, and to all internal helper documentation.
  * `quick_check_vcf()` no longer uses `print()` to format the
    multiple-ALT warning.

# mSigSpectra 0.1.2

* Initial CRAN submission.
* Provides a four-step pipeline for building mutational-spectrum
  catalogs from VCF files: `read_vcf()`, `split_vcf()`,
  `annotate_sbs_or_dbs_vcf()` / `annotate_id_vcf()`, and
  `vcf_to_sbs_catalog()` / `vcf_to_dbs_catalog()` /
  `vcf_to_id_catalog()`.
* Supports SBS, DBS, and indel (ID) catalogs for GRCh37, GRCh38,
  and GRCm38 reference genomes or any BSgenome genome.
  Adds transcript-strand annotation where transcript-ranges info is available.
* Ships example Strelka and Mutect VCFs in `inst/extdata/` and a
  vignette demonstrating the full pipeline.

