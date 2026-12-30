# Add sequence context and transcript information to an in-memory ID (insertion/deletion) VCF, and confirm that they match the given reference genome

Add sequence context and transcript information to an in-memory ID
(insertion/deletion) VCF, and confirm that they match the given
reference genome

## Usage

``` r
justify_id_vcf(
  ID.vcf,
  ref.genome,
  name.of.VCF = NULL,
  suppress.discarded.variants.warnings = TRUE,
  explain_indels = 1,
  context_width_multiplier = 20L,
  trans_ranges = NULL,
  not_in_genome = c("stop", "drop"),
  not_in_transcripts = c("drop", "stop")
)
```

## Arguments

- ID.vcf:

  An in-memory ID (insertion/deletion) VCF as a `data.frame`, a
  `data.table` or a tibble. It is converted to a `data.table`, and the
  table of the caller is not changed. This function expects that there
  is a "context base" to the left, for example REF = ACG, ALT = A
  (deletion of CG) or REF = A, ALT = ACC (insertion of CC).

- ref.genome:

  Can be a string or a BSgenome. If a string, it should a well-known
  name for reference genome in BSgenome

- name.of.VCF:

  Name of the VCF file.

- suppress.discarded.variants.warnings:

  If TRUE, do warn when variants that cannot be processed are discarded.

- explain_indels:

  If 0, do not explain, if 1, explain indels that were justified (via
  messages), if 2, generate messages for all indels.

- context_width_multiplier:

  Used to guess how much sequence on each side of an indel is needed to
  categorize it.

- trans_ranges:

  Optional transcript-ranges `data.table`. If `NULL`, the table of the
  package is used when there is one for `ref.genome`. This function uses
  only the chromosomes of the table, for the test that
  `not_in_transcripts` controls.

- not_in_genome:

  What to do with rows whose chromosome is not a sequence of
  `ref.genome`. `"stop"` stops with an error. `"drop"` removes the rows
  and returns them in `discarded.variants`. See the section "Chromosome
  names" in
  [`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md).

- not_in_transcripts:

  What to do with rows whose chromosome is a sequence of `ref.genome`
  but is not in the transcript table. `"drop"` removes the rows and
  returns them in `discarded.variants`. `"stop"` stops with an error.

## Value

A list of elements:

- `annotated.vcf`: A `data.table`, the input VCF with `POS`, `REF` and
  `ALT` rewritten for the left-justified indel and with these new
  columns:

  - `seq.context`: The sequence embedding the variant.

  - `seq.context.width`: The width of `seq.context` to the left of the
    indel

  - `pos_shift`

- `discarded.variants`: A `data.table`. **Non-NULL only if** there are
  variants that were excluded from the analysis. See the added extra
  column `discarded.reason` for more details.

## Details

**The position of an indel is not always well defined.** In a repeat,
and for a deletion with microhomology, the same mutation can be written
at several positions. For example, in the reference sequence `TAGGGGC`,
deleting any one of the four Gs gives the same sequence, `TAGGGC`, so a
VCF can write that deletion at the T before the first G (`REF = "TG"`)
or at any of the first three Gs (`REF = "GG"`). Variant callers and
simulators differ in which position they write. For example,
SigProfilerSimulator writes 1-bp deletions in a repeat at the right end
of the run. To give each indel one canonical position, this function
left-justifies (left-aligns) each indel: it moves the indel to the
leftmost position that gives the same sequence and rewrites `POS`, `REF`
and `ALT` to match. `pos_shift` is how far `POS` moved, so the original
position is `POS + pos_shift`. All later steps, including
transcript-strand annotation and classification, use the left-justified
`POS`, `REF` and `ALT`.

Before that, the chromosome of each row is tested against `ref.genome`
and the transcript table, and chromosome names are matched to the
sequences of the genome, as the section "Chromosome names" of
[`annotate_id_vcf()`](https://steverozen.github.io/mSigSpectra/reference/annotate_id_vcf.md)
describes.

## Examples

``` r
# See tests/testthat/test_indel_classification.R for an end-to-end example
# against a real Strelka ID VCF.
```
