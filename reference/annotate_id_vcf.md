# Annotate an in-memory ID (indel) VCF with sequence context, transcript strand, and COSMIC / Koh indel categories

Port of ICAMS's `AnnotateIDVCF()`. Justifies each indel against the
reference genome, optionally annotates transcript strand, and
categorizes each justified indel into the COSMIC 83, Koh 89, and Koh 476
schemes.

## Usage

``` r
annotate_id_vcf(
  vcf,
  ref_genome,
  trans_ranges = NULL,
  name_of_vcf = NULL,
  suppress_discarded_variants_warnings = TRUE,
  explain_indels = 1,
  context_width_multiplier = 20L,
  add_transcript_ranges = TRUE
)
```

## Arguments

- vcf:

  An in-memory ID VCF as a `data.frame` / `data.table`. Expects a
  "context base" to the left of the indel, e.g. `REF = "ACG"`,
  `ALT = "A"` (deletion of `CG`) or `REF = "A"`, `ALT = "ACC"`
  (insertion of `CC`).

- ref_genome:

  A BSgenome object or a character alias (e.g. `"GRCh37"`, `"GRCh38"`,
  `"mm10"`).

- trans_ranges:

  Optional transcript-ranges `data.table`. If `NULL` and
  `add_transcript_ranges = TRUE`, the shipped table is used when
  available for `ref_genome`.

- name_of_vcf:

  Optional name for the VCF, used only in warning / error messages.

- suppress_discarded_variants_warnings:

  If `TRUE`, do not warn when variants that cannot be processed are
  discarded.

- explain_indels:

  If `0`, do not explain. If `1`, emit messages for indels whose
  position was left-shifted by justification. If `2`, emit messages for
  all indels.

- context_width_multiplier:

  Multiplier used to guess how much flanking sequence (per side) is
  needed to categorize each indel.

- add_transcript_ranges:

  If `TRUE`, annotate transcript strand when a transcript-ranges table
  is available.

## Value

A list with:

- `annotated.vcf`: the input VCF with new columns `seq.context`,
  `seq.context.width`, `pos_shift`, `COSMIC_83`, `Koh_89`, `Koh_476`,
  and (when transcript ranges are available) the transcript columns of
  [`add_transcript_strand()`](https://steverozen.github.io/mSigSpectra/reference/add_transcript_strand.md),
  including `trans.strand` and `bothstrand`. **An indel in more than one
  transcript has one row per transcript**, so `annotated.vcf` can have
  more rows than `vcf` (see
  [`add_transcript_strand()`](https://steverozen.github.io/mSigSpectra/reference/add_transcript_strand.md)).
  To add a genic / intergenic label, call
  [`add_dna_region()`](https://steverozen.github.io/mSigSpectra/reference/add_dna_region.md)
  on it.

- `discarded.variants`: rows that could not be justified, or `NULL` if
  none were discarded.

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
