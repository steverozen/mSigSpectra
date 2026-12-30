#' Annotate an SBS or DBS VCF with flanking sequence context and transcript
#' strand
#'
#' Adds flanking sequence context via [add_seq_context()] and, when a
#' transcript-ranges table is available, transcript strand via
#' [add_transcript_strand()]. The same pipeline is appropriate for SBS and
#' DBS; DBS-specific validation (e.g. no `N` in the tetranucleotide
#' context) happens downstream in [vcf_to_dbs_catalog()].
#'
#' @section Chromosome names:
#' Substitutions on the mitochondrial chromosome and on unplaced,
#' unlocalized, alternate and fix sequences are not annotated, as for
#' indels. A row is removed, with a warning, when its `CHROM` contains
#' `GL`, `KI`, `random`, `M`, `JH`, `fix` or `alt`, or starts with `Hs`, so
#' `MT`, `chrM` and `GL000220.1` are removed. The removed rows are returned
#' in `discarded.variants` with a reason such as
#' `Chromosome name contains "M"`. Before version 0.1.4 such a row stopped
#' the function with an error, because those sequences are not in the
#' transcript table. See the section "Chromosome names" in
#' [annotate_id_vcf()] for the rules on the names that are left.
#'
#' @section The ends of a chromosome:
#' A substitution within `seq_context_width` bases of the first or the last
#' base of its chromosome cannot be given its sequence context. It is
#' removed and returned in `discarded.variants` with the reason
#' `Sequence context extends beyond the end of the chromosome`, as
#' [annotate_id_vcf()] does for an indel. Before version 0.1.4 such a row
#' stopped the function with an error.
#'
#' @param vcf A VCF as a `data.frame`, a `data.table` or a tibble, with
#'   `CHROM`, `POS`, `REF`, `ALT` columns. It is converted to a
#'   `data.table`, and the table of the caller is not changed. For SBS,
#'   `REF` and `ALT` are single bases; for
#'   DBS, both are two bases.
#' @param ref_genome A BSgenome object or a character alias accepted by
#'   [normalize_genome_arg()].
#' @param trans_ranges Optional transcript-ranges `data.table`. If `NULL`,
#'   the shipped table is used when available for `ref_genome`.
#' @param seq_context_width Width (per side) of the flanking-sequence
#'   window. A width of 10 gives a window of 21 bases.
#' @param name_of_vcf Optional VCF name used in warnings.
#'
#' @return A list with:
#'   * `annotated.vcf`: a `data.table`, the input VCF with new columns
#'     `seq.<N>bases` and
#'     (when transcript ranges are available) the transcript columns of
#'     [add_transcript_strand()], including `trans.strand` and `bothstrand`.
#'     **A variant in more than one transcript has one row per
#'     transcript**, so `annotated.vcf` can have more rows than `vcf` (see
#'     [add_transcript_strand()]).
#'   * `discarded.variants`: the rows that were removed because of their
#'     chromosome name or because they are at the end of a chromosome, with
#'     the reason in the column `discarded.reason`, or `NULL` if every row
#'     was annotated. See the sections "Chromosome names" and "The ends of
#'     a chromosome".
#'
#' @export
annotate_sbs_or_dbs_vcf <- function(vcf,
                                    ref_genome,
                                    trans_ranges = NULL,
                                    seq_context_width = 10L,
                                    name_of_vcf = NULL) {
  vcf <- as_vcf_data_table(vcf)
  if (nrow(vcf) == 0L) {
    return(list(annotated.vcf = vcf, discarded.variants = NULL))
  }

  # Rows on the mitochondrial chromosome and on unplaced sequences are
  # removed, as annotate_id_vcf() does. They are not in the transcript
  # table, and until 0.1.4 one such row stopped the function with an error.
  cleaned <- standard_chrom_name_new(vcf, name.of.VCF = name_of_vcf)
  vcf <- cleaned$df
  discarded <- cleaned$discarded.variants
  if (nrow(vcf) == 0L) {
    return(list(annotated.vcf = vcf, discarded.variants = discarded))
  }

  # A substitution so close to the end of its chromosome that the window of
  # add_seq_context() runs past the end cannot be given its sequence
  # context. BSgenome::getSeq() stops with an error for such a window, which
  # until 0.1.4 stopped the annotation of the whole VCF. Remove the row
  # instead, as annotate_id_vcf() does for an indel.
  genome <- normalize_genome_arg(ref_genome)
  chr_names <- check_and_fix_chrom_names(
    vcf.df = vcf, ref.genome = genome, name.of.VCF = name_of_vcf
  )
  chrom_length <- GenomeInfoDb::seqlengths(genome)[chr_names]
  beyond_end <- which(
    vcf$POS - seq_context_width < 1 |
      vcf$POS + seq_context_width > chrom_length
  )
  if (length(beyond_end) > 0L) {
    to_remove <- vcf[beyond_end, ]
    to_remove$discarded.reason <-
      "Sequence context extends beyond the end of the chromosome"
    discarded <- data.table::rbindlist(list(discarded, to_remove), fill = TRUE)
    vcf <- vcf[-beyond_end, ]
    if (nrow(vcf) == 0L) {
      return(list(annotated.vcf = vcf, discarded.variants = discarded))
    }
  }

  vcf <- add_seq_context(
    vcf, ref_genome = ref_genome,
    seq_context_width = seq_context_width, name_of_vcf = name_of_vcf
  )

  resolved_ranges <- infer_trans_ranges(ref_genome, trans_ranges)
  if (!is.null(resolved_ranges)) {
    vcf <- add_transcript_strand(
      vcf, ref_genome = ref_genome,
      trans_ranges = resolved_ranges, name_of_vcf = name_of_vcf
    )
  }

  list(
    annotated.vcf = data.table::as.data.table(vcf),
    discarded.variants = discarded
  )
}
