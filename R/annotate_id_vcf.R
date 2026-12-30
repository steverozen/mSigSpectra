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
#' @section Chromosome names:
#' Indels on the mitochondrial chromosome and on unplaced, unlocalized,
#' alternate and fix sequences are not annotated. A row is removed when its
#' `CHROM` contains `GL`, `KI`, `random`, `M`, `JH`, `fix` or `alt`, or
#' starts with `Hs`. The test is case sensitive and looks at part of the
#' name, so `MT`, `chrM`, `GL000220.1`, `chrUn_KI270742v1` and
#' `chr1_KI270706v1_random` are all removed. The removed rows are returned
#' in `discarded.variants` with a reason such as
#' `Chromosome name contains "M"`. For the three genomes that the package
#' knows by name, this leaves the autosomes, X and Y, with one exception:
#' the Epstein-Barr virus sequence `NC_007605` and the decoy sequence
#' `hs37d5` of `BSgenome.Hsapiens.1000genomes.hs37d5` are not removed, and
#' an indel on one of them is annotated like the others.
#'
#' A name that is left has to be a sequence of `ref_genome`, with or without
#' the prefix `chr`. The prefix does not have to be the same in the VCF and
#' in the genome: `1` and `chr1` both work with a genome that uses either
#' form, and `CHROM` is returned as it was given. Two things stop the
#' function with an error. The first is a VCF that mixes the two forms, such
#' as `chr1` and `2`. The second is a prefix that is not lowercase, such as
#' `Chr1` or `CHR1`. For a human genome `23` and `24` are read as X and Y,
#' and for a mouse genome `20` and `21`.
#'
#' @section Rows that are not annotated:
#' A row that is not a plain insertion or deletion on one of those
#' chromosomes is removed and returned in `discarded.variants`, with the
#' reason in the column `discarded.reason`. A plain deletion is written
#' like `REF = "ACG"`, `ALT = "A"` and a plain insertion like `REF = "A"`,
#' `ALT = "ACC"`, so the shorter allele is the one base before the indel.
#' The reasons are:
#'
#' * `Chromosome name contains "..."`, described above.
#' * `Complex indel`: `REF` and `ALT` differ in length and in their first
#'   base, as in `REF = "AG"`, `ALT = "T"`.
#' * `Complex indel: shorter allele has more than one base`: `REF` and
#'   `ALT` share their first base, but both have more than one base, as in
#'   `REF = "ACG"`, `ALT = "ATTTT"`. This is a deletion and an insertion at
#'   once. A plain indel that is only written with extra shared bases, such
#'   as `REF = "CAA"`, `ALT = "CA"`, is not rejected. It is first rewritten
#'   in its shortest form, here `REF = "CA"`, `ALT = "C"` (see
#'   [expand_multi_allele_rows()]).
#' * `ID variant whose REF alleles do not match the extracted sequence from
#'   ref.genome`: `REF` is not what the reference genome has at `POS`. This
#'   usually means that the VCF was made with another genome build.
#' * `Sequence context extends beyond the end of the chromosome`: the indel
#'   is so close to the first or last base of its chromosome that the
#'   sequence context it needs, 20 times its length on each side and 21
#'   bases at least, does not fit.
#' * `Variant has ambiguous REF base`: the first base of `REF` is not A, C,
#'   G or T, for example N.
#' * `Inserted or deleted sequence has a base other than A, C, G or T`: an
#'   inserted or deleted base is undetermined, as in `REF = "A"`,
#'   `ALT = "AN"` or `ALT = "ANN"`. The repeat count and the microhomology
#'   of such an indel cannot be determined.
#' * `ID variant with same number of bases for REF and ALT alleles`: a
#'   substitution in an indel VCF.
#' * `ALT allele of a multi-allele row is not a nucleotide sequence`: an
#'   allele such as `*` on a row with several alleles.
#' * `Variant with same REF and ALT`, `Variant has empty REF or ALT
#'   alleles` and `REF or ALT is NA`.
#'
#' A row is not removed because it shares its position with another row.
#' Two different indels at one position are both annotated, and a row with
#' several `ALT` alleles (`ALT = "GC,GT"`) is split into one row per allele
#' first. See the sections "Two variants at one position" and "Several ALT
#' alleles on one row" in [vcf_to_id_catalog()].
#'
#' @param vcf An in-memory ID VCF as a `data.frame`, a `data.table` or a
#'   tibble. It is converted to a
#'   `data.table`, and the table of the caller is not changed. Expects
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
#'   * `annotated.vcf`: a `data.table`, the input VCF with new columns
#'     `seq.context`,
#'     `seq.context.width`, `pos_shift`, `COSMIC_83`, `Koh_89`, `Koh_476`,
#'     and (when transcript ranges are available) the transcript columns of
#'     [add_transcript_strand()], including `trans.strand` and `bothstrand`.
#'     **An indel in more than one transcript has one row per transcript**,
#'     so `annotated.vcf` can have more rows than `vcf` (see
#'     [add_transcript_strand()]). To add a genic / intergenic label, call
#'     [add_dna_region()] on it.
#'   * `discarded.variants`: a `data.table` of the rows that were not
#'     annotated, with the
#'     reason in the column `discarded.reason`, or `NULL` if every row was
#'     annotated. See the sections "Chromosome names" and "Rows that are not
#'     annotated".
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
  vcf <- as_vcf_data_table(vcf)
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
#' @param vcf A `data.frame`, a `data.table` or a tibble annotated by
#'   [add_transcript_strand()], so that it has a `trans.strand` column. It
#'   is converted to a `data.table`, and the table of the caller is not
#'   changed.
#'
#' @return `vcf` as a `data.table` with a `dna.region` column added at the
#'   end. If `vcf` has no `trans.strand` column, it is returned unchanged
#'   with a message, because genic and intergenic cannot be told apart.
#'
#' @export
add_dna_region <- function(vcf) {
  vcf <- as_vcf_data_table(vcf)
  if (!"trans.strand" %in% colnames(vcf)) {
    message("No trans.strand column, so dna.region was not added")
    return(vcf)
  }
  vcf <- rename_column_if_present(vcf, "dna.region")
  vcf[, dna.region := ifelse(trans.strand %in% c("+", "-"), "G", "I")]
  vcf
}
