# Annotate an SBS or DBS VCF with flanking sequence context and transcript strand

Adds flanking sequence context via
[`add_seq_context()`](https://steverozen.github.io/mSigSpectra/reference/add_seq_context.md)
and, when a transcript-ranges table is available, transcript strand via
[`add_transcript_strand()`](https://steverozen.github.io/mSigSpectra/reference/add_transcript_strand.md).
The same pipeline is appropriate for SBS and DBS; DBS-specific
validation (e.g. no `N` in the tetranucleotide context) happens
downstream in
[`vcf_to_dbs_catalog()`](https://steverozen.github.io/mSigSpectra/reference/vcf_to_dbs_catalog.md).

## Usage

``` r
annotate_sbs_or_dbs_vcf(
  vcf,
  ref_genome,
  trans_ranges = NULL,
  seq_context_width = 10L,
  name_of_vcf = NULL,
  not_in_genome = c("stop", "drop"),
  not_in_transcripts = c("drop", "stop")
)
```

## Arguments

- vcf:

  A VCF as a `data.frame`, a `data.table` or a tibble, with `CHROM`,
  `POS`, `REF`, `ALT` columns. It is converted to a `data.table`, and
  the table of the caller is not changed. For SBS, `REF` and `ALT` are
  single bases; for DBS, both are two bases.

- ref_genome:

  A BSgenome object or a character alias accepted by
  [`normalize_genome_arg()`](https://steverozen.github.io/mSigSpectra/reference/normalize_genome_arg.md).

- trans_ranges:

  Optional transcript-ranges `data.table`. If `NULL`, the shipped table
  is used when available for `ref_genome`.

- seq_context_width:

  Width (per side) of the flanking-sequence window. A width of 10 gives
  a window of 21 bases.

- name_of_vcf:

  Optional VCF name used in warnings.

- not_in_genome:

  What to do with rows whose chromosome is not a sequence of
  `ref_genome`. `"stop"` stops with an error. `"drop"` removes the rows
  with a warning and returns them in `discarded.variants`. See the
  section "Chromosome names".

- not_in_transcripts:

  What to do with rows whose chromosome is a sequence of `ref_genome`
  but is not in the transcript table. `"drop"` removes the rows with a
  warning and returns them in `discarded.variants`. `"stop"` stops with
  an error. See the section "Chromosome names".

## Value

A list with:

- `annotated.vcf`: a `data.table`, the input VCF with new columns
  `seq.<N>bases` and (when transcript ranges are available) the
  transcript columns of
  [`add_transcript_strand()`](https://steverozen.github.io/mSigSpectra/reference/add_transcript_strand.md),
  including `trans.strand` and `bothstrand`. **A variant in more than
  one transcript has one row per transcript**, so `annotated.vcf` can
  have more rows than `vcf` (see
  [`add_transcript_strand()`](https://steverozen.github.io/mSigSpectra/reference/add_transcript_strand.md)).

- `discarded.variants`: the rows that were removed because of their
  chromosome or because they are at the end of a chromosome, with the
  reason in the column `discarded.reason`, or `NULL` if every row was
  annotated. See the sections "Chromosome names" and "The ends of a
  chromosome".

## Chromosome names

The two tests of
[`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
are made on the chromosome of each row before the row is annotated: is
the chromosome a sequence of `ref_genome` (`not_in_genome`), and is it
in the transcript table (`not_in_transcripts`). With the transcript
tables of the package, which have the autosomes, X and Y, substitutions
on the mitochondrial chromosome and on unplaced, unlocalized, alternate,
fix, virus and decoy sequences are removed with a warning. They are
returned in `discarded.variants` with the reason
`Chromosome is not in the transcript table`. Before version 0.1.4 such a
row stopped the function with an error. See the section "Chromosome
names" in
[`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
for what happens when there is no transcript table and for how a name is
matched to the genome.

## The ends of a chromosome

A substitution within `seq_context_width` bases of the first or the last
base of its chromosome cannot be given its sequence context. It is
removed and returned in `discarded.variants` with the reason
`Sequence context extends beyond the end of the chromosome`, as
[`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
does for an indel. Before version 0.1.4 such a row stopped the function
with an error.
