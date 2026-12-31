# Submission

This is an update of mSigSpectra from 0.1.3, the version on CRAN, to 0.1.4.
It is mainly a bug-fix release. Many of the fixes are related to variability
in how different callers represent unusual situations in VCFs (e.g. sites
with 2 alternate alleles) and variability in which "non-standard"
chromosomes (contigs) are included in VCFs.

* The functions that build indel spectra, `annot_vcf_to_476_catalog()`,
  `annot_vcf_to_89_catalog()` and `annot_vcf_to_83_catalog()`, discarded,
  without a warning, variants whose class label was not one of the canonical
  indel class labels. They now stop with an error that names the labels.
* The indel spectra now count every indel when two indels are at one
  position. Previously only one of two different indels at one position was
  counted. `vcf_to_sbs_catalog()` already counted two substitutions at one
  position correctly.
* A VCF row that lists several `ALT` alleles separated by commas, of indels or
  of substitutions, was discarded. It is now split into one row per allele.
  `check_and_remove_discarded_variants()` no longer discards two rows that
  differ only in `ALT`.
* A VCF row that is written with bases that `REF` and `ALT` share, such as
  `REF = "ATG"`, `ALT = "AT"` for the deletion of one G, is now rewritten
  in its shortest form, here `TG` to `T`, and counted as a plain deletion.
  Previously `annotate_id_vcf()` rejected such a row as a complex indel. In
  one set of Platypus calls, 15.6% of the indel rows are written this way.
* `annotate_id_vcf()` no longer stops with an error in three situations: a
  variant on the mitochondrial chromosome or on an unplaced contig, an indel
  whose sequence context runs past the end of its chromosome, and a plain
  data frame as input when a row has to be discarded. In the first two the
  variant is returned in `discarded.variants` with a reason.
* `vcf_to_sbs_catalog()` and `vcf_to_dbs_catalog()` counted a substitution
  once per transcript when they were given a plain data frame and not a
  `data.table`. They now count it once.
* Every exported function that takes a VCF as a table now converts it to a
  `data.table` first, so a `data.frame`, a `data.table` and a tibble give
  the same results.
* `annotate_sbs_or_dbs_vcf()` no longer stops with an error for a
  substitution on the mitochondrial chromosome or on an unplaced contig, or
  for a substitution at the end of a chromosome. It returns such a row in
  `discarded.variants` with a reason.
* `annotate_id_vcf()` and `annotate_sbs_or_dbs_vcf()` no longer stop with
  an error for a VCF row on the Epstein-Barr virus sequence or the decoy
  sequence of `BSgenome.Hsapiens.1000genomes.hs37d5`. Such a row is
  returned in `discarded.variants` with a reason.
* The two annotators now decide which VCF rows to annotate by comparing the
  chromosome of each row with the reference genome and with the transcript
  table, in place of a list of name patterns. Two new arguments,
  `not_in_genome` and `not_in_transcripts`, say whether a row that fails a
  test is removed or stops the function. With the defaults and the three
  genomes that the package has a transcript table for, the same rows are
  annotated as before.
* `vcf_to_id_catalog(type = "ID83")` no longer stops with an error for an
  indel of the undetermined base `N`. `annotate_id_vcf()` now discards an
  indel whose inserted or deleted bases include such a base, with a
  recorded reason.
* A `browser()` call that was left in the internal function
  `gen_89_type_string()` is removed. It was in a branch that the exported
  functions do not reach. That branch now raises an error.
* The help pages and the README now describe which chromosome names are
  removed, how two variants at one position and VCF rows with several `ALT`
  alleles are counted, and the reasons for which a variant is discarded.
* The compiled routine is registered with `R_forceSymbols(dll, TRUE)`, which
  `R CMD check` in R-devel now asks for.
* New exported functions `build_one_file_rosetta()`, `add_dna_region()`,
  `change_476_type_ids_to_closed_intervals()` and
  `change_89_type_ids_to_closed_intervals()`.

`NEWS.md` lists all the changes.

## R CMD check results

0 ERRORs, 0 WARNINGs and 1 NOTE in each of the five environments of the
r-lib/actions/check-r-package GitHub Actions matrix (macOS-latest release,
Windows-latest release, Ubuntu-latest devel / release / oldrel-1, run
https://github.com/steverozen/mSigSpectra/actions/runs/52837152481), with
the four CRAN incoming-feasibility environment variables set
(`_R_CHECK_CRAN_INCOMING_`, `_R_CHECK_CRAN_INCOMING_REMOTE_`,
`_R_CHECK_CRAN_INCOMING_CHECK_FILE_URIS_`,
`_R_CHECK_CRAN_INCOMING_USE_ASPELL_`).

The devel job of that matrix ran R-devel (2026-12-29 r91195).

0 ERRORs, 0 WARNINGs and 0 NOTEs on a local `R CMD check --as-cran` run on
Linux under R 4.6.0, with the same four variables set and aspell installed.

## Notes seen on CI

Each of the five CI jobs reported the same single NOTE:

```
* checking CRAN incoming feasibility ... NOTE
Maintainer: 'Steve Rozen <steverozen@pm.me>'
No suitable spell-checker program found
```

The GitHub Actions runners do not have aspell installed, so this NOTE comes
from the runners and not from the package. The local check, which does have
aspell, reported neither this NOTE nor a spelling NOTE.

## Reverse dependencies

mSigSpectra does not have reverse dependencies on CRAN.
