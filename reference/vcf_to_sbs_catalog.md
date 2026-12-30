# Build an SBS mutational-spectrum catalog from an annotated SBS VCF

Returns a single spectrum matrix of the requested `type`. Intermediate
matrices for the other SBS resolutions are still computed (cheap) but
not returned, keeping the public API focused on "one call, one spectrum
type".

## Usage

``` r
vcf_to_sbs_catalog(
  annotated_vcf,
  type = c("SBS96", "SBS192", "SBS1536"),
  ref_genome = NULL,
  region = "unknown",
  sample_name = "count"
)
```

## Arguments

- annotated_vcf:

  An SBS VCF annotated by
  [`annotate_sbs_or_dbs_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_sbs_or_dbs_vcf.md).
  May be the bare annotated `data.table` or the full
  `list(annotated.vcf, discarded.variants)` returned by the annotator.
  Must contain a `seq.<N>bases` column; for `type = "SBS192"` also
  requires `trans.strand` / `bothstrand`.

- type:

  One of `"SBS96"`, `"SBS192"`, `"SBS1536"`.

- ref_genome:

  Optional BSgenome object or alias; recorded on the output spectrum.

- region:

  One of `"genome"`, `"exome"`, `"transcript"`, `"unknown"`.

- sample_name:

  Column name for the single-sample spectrum matrix.

## Value

A single-column numeric matrix with spectrum attributes (see
[`as_catalog()`](https://steverozen.github.io/mSigSpectra/reference/as_catalog.md)).

## Two substitutions at one position

A tumor can have two different substitutions at one position, for
example C to G on one allele and C to A on the other. A VCF writes them
on two rows, or on one row with `ALT = "G,A"`, which
[`split_vcf()`](https://steverozen.github.io/mSigSpectra/reference/split_vcf.md)
splits into two rows. Either way both are counted, each in its own
category. A variant is identified by `CHROM`, `POS`, `REF` and `ALT`,
and only rows that agree on all four are counted once.

This is rare. The consensus substitution calls of the Pan-Cancer
Analysis of Whole Genomes (PCAWG) Consortium (2020) for 2,709 tumors
have 45,179,461 substitutions and 10 positions with two different
substitutions, all on two rows. An example is a chronic lymphocytic
leukemia with two rows at one position in an immunoglobulin heavy chain
gene, one row for C to G and one for C to A. Six of the ten positions
are like this one: in a lymphoma or a chronic lymphocytic leukemia, and
in the immunoglobulin heavy chain locus on chromosome 14 or the
immunoglobulin lambda locus on chromosome 22, which B cells mutate at a
high rate. In the Hartwig Medical Foundation whole genome sequences,
which write several alleles on one row, 150 of 11,264,425 rows in 300
tumors listed two substitutions. The section "Two variants at one
position" in
[`vcf_to_id_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_id_catalog.md)
has the corresponding numbers for indels, where this is more common.

## References

The ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium (2020).
Pan-cancer analysis of whole genomes. *Nature* 578, 82-93.
[doi:10.1038/s41586-020-1969-6](https://doi.org/10.1038/s41586-020-1969-6)
.
