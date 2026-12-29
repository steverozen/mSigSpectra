# Submission

This is an update of mSigSpectra from 0.1.3, the version on CRAN, to 0.1.4.
It is mainly a bug-fix release.

* The indel catalog builders `annot_vcf_to_476_catalog()`,
  `annot_vcf_to_89_catalog()` and `annot_vcf_to_83_catalog()` discarded,
  without a warning, variants whose class label was not one of the canonical
  row labels. They now stop with an error that names the labels.
* The catalogs now count every variant when two variants are at one
  position. Previously only one of two different indels at one position was
  counted, and a row that listed several `ALT` alleles separated by commas
  was discarded. Such a row is now split into one row per allele.
* A `browser()` call that was left in `gen_89_type_string()` is removed. That
  branch now raises an error.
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
https://github.com/steverozen/mSigSpectra/actions/runs/52470596969), with
the four CRAN incoming-feasibility environment variables set
(`_R_CHECK_CRAN_INCOMING_`, `_R_CHECK_CRAN_INCOMING_REMOTE_`,
`_R_CHECK_CRAN_INCOMING_CHECK_FILE_URIS_`,
`_R_CHECK_CRAN_INCOMING_USE_ASPELL_`).

0 ERRORs, 0 WARNINGs and 0 NOTEs on local `R CMD check --as-cran` runs on
Linux under R 4.6.0 and under R-devel (2026-04-23 r89955), with the same
four variables set and aspell installed.

## Notes seen on CI

Each of the five CI jobs reported the same single NOTE:

```
* checking CRAN incoming feasibility ... NOTE
Maintainer: 'Steve Rozen <steverozen@pm.me>'
No suitable spell-checker program found
```

The GitHub Actions runners do not have aspell installed, so this NOTE comes
from the runners and not from the package. The local checks, which do have
aspell, reported neither this NOTE nor a spelling NOTE.

## Reverse dependencies

mSigSpectra does not have reverse dependencies on CRAN.
