#' Annotate an in-memory ID (indel) VCF with sequence context, transcript
#' strand, and COSMIC / Koh indel categories
#'
#' Port of ICAMS's `AnnotateIDVCF()`. Justifies each indel against the
#' reference genome, optionally annotates transcript strand, and categorizes
#' each justified indel into the COSMIC 83, Koh 89, and Koh 476 schemes.
#'
#' **The position of an indel is not always well defined.** In a repeat,
#' and for a deletion with microhomology, the same mutation can be written
#' at several positions. For example, in the reference sequence `TAGGGGC`,
#' deleting any one of the four Gs gives the same sequence, `TAGGGC`, so a
#' VCF can write that deletion at the T before the first G (`REF = "TG"`)
#' or at any of the first three Gs (`REF = "GG"`). Variant callers and
#' simulators differ in which position they write. For example,
#' SigProfilerSimulator writes 1-bp deletions in a repeat at the right end
#' of the run. To give each indel one canonical position, this function
#' left-justifies (left-aligns) each indel: it moves the indel to the
#' leftmost position that gives the same sequence and rewrites `POS`,
#' `REF` and `ALT` to match. `pos_shift` is how far `POS` moved, so the
#' original position is `POS + pos_shift`. All later steps, including
#' transcript-strand annotation and classification, use the left-justified
#' `POS`, `REF` and `ALT`.
#'
#' @param vcf An in-memory ID VCF as a `data.frame` / `data.table`. Expects
#'   a "context base" to the left of the indel, e.g. `REF = "ACG"`,
#'   `ALT = "A"` (deletion of `CG`) or `REF = "A"`, `ALT = "ACC"` (insertion
#'   of `CC`).
#' @param ref_genome A BSgenome object or a character alias (e.g.
#'   `"GRCh37"`, `"GRCh38"`, `"mm10"`).
#' @param trans_ranges Optional transcript-ranges `data.table`. If `NULL`
#'   and `add_transcript_ranges = TRUE`, the shipped table is used when
#'   available for `ref_genome`.
#' @param name_of_vcf Optional name for the VCF, used only in warning /
#'   error messages.
#' @param suppress_discarded_variants_warnings If `TRUE`, do not warn when
#'   variants that cannot be processed are discarded.
#' @param explain_indels If `0`, do not explain. If `1`, emit messages for
#'   indels whose position was left-shifted by justification. If `2`, emit
#'   messages for all indels.
#' @param context_width_multiplier Multiplier used to guess how much
#'   flanking sequence (per side) is needed to categorize each indel.
#' @param add_transcript_ranges If `TRUE`, annotate transcript strand when a
#'   transcript-ranges table is available.
#'
#' @return A list with:
#'   * `annotated.vcf`: the input VCF with new columns `seq.context`,
#'     `seq.context.width`, `pos_shift`, `COSMIC_83`, `Koh_89`, `Koh_476`,
#'     and (when transcript ranges are available) the transcript columns of
#'     [add_transcript_strand()], including `trans.strand` and `bothstrand`.
#'     **An indel in more than one transcript has one row per transcript**,
#'     so `annotated.vcf` can have more rows than `vcf` (see
#'     [add_transcript_strand()]). To add a genic / intergenic label, call
#'     [add_dna_region()] on it.
#'   * `discarded.variants`: rows that could not be justified, or `NULL` if
#'     none were discarded.
#'
#' @export
annotate_id_vcf <- function(vcf,
                            ref_genome,
                            trans_ranges = NULL,
                            name_of_vcf = NULL,
                            suppress_discarded_variants_warnings = TRUE,
                            explain_indels = 1,
                            context_width_multiplier = 20L,
                            add_transcript_ranges = TRUE) {
  justified <- justify_id_vcf(
    ID.vcf = vcf,
    ref.genome = ref_genome,
    name.of.VCF = name_of_vcf,
    suppress.discarded.variants.warnings = suppress_discarded_variants_warnings,
    explain_indels = explain_indels,
    context_width_multiplier = context_width_multiplier
  )

  ann <- data.table::as.data.table(justified$annotated.vcf)
  discarded <- justified$discarded.variants

  if (nrow(ann) == 0L) {
    return(list(annotated.vcf = ann, discarded.variants = discarded))
  }

  if (add_transcript_ranges) {
    resolved_ranges <- infer_trans_ranges(ref_genome, trans_ranges)
    if (!is.null(resolved_ranges)) {
      ann <- add_transcript_strand(
        ann,
        ref_genome = ref_genome,
        trans_ranges = resolved_ranges,
        name_of_vcf = name_of_vcf
      )
      ann <- data.table::as.data.table(ann)
    }
  }

  cats <- categorize_indels_in_vcf(ann)
  indel_info_df <- data.table::rbindlist(cats, fill = TRUE)
  ann <- cbind(ann, indel_info_df)

  list(annotated.vcf = ann, discarded.variants = discarded)
}

#' Label each variant as genic or intergenic
#'
#' Port of the `dna.region` column that ICAMS computes in
#' `CreateOneColIDMatrix()`. A variant is genic (`"G"`) if it falls within a
#' transcript, that is, if `trans.strand` is `"+"` or `"-"`, and intergenic
#' (`"I"`) otherwise. A variant within transcripts on both strands is genic.
#'
#' @param vcf A `data.frame` / `data.table` annotated by
#'   [add_transcript_strand()], so that it has a `trans.strand` column.
#'
#' @return `vcf` as a `data.table` with a `dna.region` column added at the
#'   end. If `vcf` has no `trans.strand` column, it is returned unchanged
#'   with a message, because genic and intergenic cannot be told apart.
#'
#' @export
add_dna_region <- function(vcf) {
  vcf <- data.table::as.data.table(vcf)
  if (!"trans.strand" %in% colnames(vcf)) {
    message("No trans.strand column, so dna.region was not added")
    return(vcf)
  }
  vcf <- rename_column_if_present(vcf, "dna.region")
  vcf[, dna.region := ifelse(trans.strand %in% c("+", "-"), "G", "I")]
  vcf
}
