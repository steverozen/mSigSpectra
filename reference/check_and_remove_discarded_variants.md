# Check a VCF for common variant-level problems and remove the offenders

First splits each row that lists more than one `ALT` allele, separated
by commas, into one row per allele, so the output can have more rows
than `vcf`. Each allele of a split row is rewritten without the bases it
shares with `REF` (see the section "Several ALT alleles on one row" in
[`vcf_to_id_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_id_catalog.md)
and
[`expand_multi_allele_rows()`](https://steverozen.github.io/mSigSpectra/reference/expand_multi_allele_rows.md)).
A row with one allele that is written with bases that `REF` and `ALT`
share, such as `REF = "CAA"`, `ALT = "CA"`, is rewritten in the same way
when that makes it a single base substitution, a doublet substitution or
a plain indel. Then removes:

- Rows with identical REF and ALT.

- Stray `#CHROM` header repeats.

- Duplicated (CHROM, POS, REF, ALT) rows (keeping one copy). Rows that
  share `CHROM`, `POS` and `REF` but differ in `ALT` are different
  variants and are kept.

- `ALT` alleles of multi-allele rows that are not nucleotide sequences,
  such as `*`.

- Rows on the mitochondrial chromosome and on unplaced, unlocalized,
  alternate, fix, virus and decoy sequences: those whose `CHROM`
  contains `GL`, `KI`, `random`, `M`, `JH`, `fix`, `alt`, `NC_007605` or
  `hs37d5`, or starts with `Hs`. The test is case sensitive and looks at
  part of the name, so `MT`, `chrM` and `GL000220.1` are removed. When
  `chr_names_to_process` is supplied, the rows whose `CHROM` is not in
  it are removed instead. This function is not given a reference genome,
  so it goes by the name. The annotators
  [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
  and
  [`annotate_sbs_or_dbs_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_sbs_or_dbs_vcf.md)
  compare each chromosome with the reference genome and the transcript
  table (see the section "Chromosome names" in
  [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)).

- Substitutions of length \> 2 (e.g. `ACT>TGA`).

- Complex indels (`REF[1] != ALT[1]`).

- Wrong DBS rows where REF and ALT share a base at the same position and
  that were not rewritten as a single base substitution, because an
  allele has a letter other than A, C, G, T and N.

- Variants whose first REF base is not in `{A, C, G, T}`.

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

  A VCF as a `data.frame`, a `data.table` or a tibble. It is converted
  to a `data.table`, and the table of the caller is not changed.

- name_of_vcf:

  Optional name, used in warning messages.

- chr_names_to_process:

  Optional character vector of chromosome names to keep. It replaces the
  test on the chromosome name described above.

## Value

A list with element `df`, a `data.table` of the retained rows of `vcf`,
and, only when at least one row was removed, element
`discarded.variants`, a `data.table` of the removed rows with an added
character column `discarded.reason` explaining why each row was
discarded.

## Details

The function does not change `CHROM`. It does not add or remove a `chr`
prefix, which the annotators do when they look up the reference genome
(see the section "Chromosome names" in
[`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)).
