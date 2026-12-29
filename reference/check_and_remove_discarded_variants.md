# Check a VCF for common variant-level problems and remove the offenders

First splits each row that lists more than one `ALT` allele, separated
by commas, into one row per allele, so the output can have more rows
than `vcf` (see the section "Two variants at one position" in
[`vcf_to_id_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_id_catalog.md)).
Then removes:

- Rows with identical REF and ALT.

- Stray `#CHROM` header repeats.

- Duplicated (CHROM, POS, REF, ALT) rows (keeping one copy). Rows that
  share `CHROM`, `POS` and `REF` but differ in `ALT` are different
  variants and are kept.

- `ALT` alleles of multi-allele rows that are not nucleotide sequences,
  such as `*`.

- Non-standard chromosome names (or those outside `chr_names_to_process`
  when supplied).

- Substitutions of length \> 2 (e.g. `ACT>TGA`).

- Complex indels (`REF[1] != ALT[1]`).

- Wrong DBS rows where REF and ALT share a base at the same position.

- Variants whose REF base is not in `{A, C, G, T}`.

## Usage

``` r
check_and_remove_discarded_variants(
  vcf,
  name_of_vcf = NULL,
  chr_names_to_process = NULL
)
```

## Arguments

- vcf:

  A VCF as a data.frame / data.table.

- name_of_vcf:

  Optional name, used in warning messages.

- chr_names_to_process:

  Optional character vector of chromosome names to keep (overrides the
  default non-standard-contig filter).

## Value

A list with element `df`, the retained rows of `vcf` (same class as the
input), and, only when at least one row was removed, element
`discarded.variants`, a data.table of the removed rows with an added
character column `discarded.reason` explaining why each row was
discarded.
