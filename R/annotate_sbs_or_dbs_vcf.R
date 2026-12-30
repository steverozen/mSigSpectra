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
#' The two tests of [annotate_id_vcf()] are made on the chromosome of each
#' row before the row is annotated: is the chromosome a sequence of
#' `ref_genome` (`not_in_genome`), and is it in the transcript table
#' (`not_in_transcripts`). With the transcript tables of the package,
#' which have the autosomes, X and Y, substitutions on the mitochondrial
#' chromosome and on unplaced, unlocalized, alternate, fix, virus and decoy
#' sequences are removed with a warning. They are returned in
#' `discarded.variants` with the reason
#' `Chromosome is not in the transcript table`. Before version 0.1.4 such a
#' row stopped the function with an error. See the section "Chromosome
#' names" in [annotate_id_vcf()] for what happens when there is no
#' transcript table and for how a name is matched to the genome.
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
#' @param not_in_genome What to do with rows whose chromosome is not a
#'   sequence of `ref_genome`. `"stop"` stops with an error. `"drop"`
#'   removes the rows with a warning and returns them in
#'   `discarded.variants`. See the section "Chromosome names".
#' @param not_in_transcripts What to do with rows whose chromosome is a
#'   sequence of `ref_genome` but is not in the transcript table. `"drop"`
#'   removes the rows with a warning and returns them in
#'   `discarded.variants`. `"stop"` stops with an error. See the section
#'   "Chromosome names".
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
#'     chromosome or because they are at the end of a chromosome, with
#'     the reason in the column `discarded.reason`, or `NULL` if every row
#'     was annotated. See the sections "Chromosome names" and "The ends of
#'     a chromosome".
#'
#' @export
annotate_sbs_or_dbs_vcf <- function(vcf,
                                    ref_genome,
                                    trans_ranges = NULL,
                                    seq_context_width = 10L,
                                    name_of_vcf = NULL,
                                    not_in_genome = c("stop", "drop"),
                                    not_in_transcripts = c("drop", "stop")) {
  not_in_genome <- match.arg(not_in_genome)
  not_in_transcripts <- match.arg(not_in_transcripts)
  vcf <- as_vcf_data_table(vcf)
  if (nrow(vcf) == 0L) {
    return(list(annotated.vcf = vcf, discarded.variants = NULL))
  }

  # The test on the chromosome of each row: is it in the reference genome,
  # and is it in the transcript table, as in annotate_id_vcf(). With the
  # transcript tables of the package the second test removes rows on the
  # mitochondrial chromosome and on unplaced sequences. Until 0.1.4 one such
  # row stopped the function with an error.
  genome <- normalize_genome_arg(ref_genome)
  resolved_ranges <- infer_trans_ranges(genome, trans_ranges)
  cleaned <- select_rows_by_chromosome(
    vcf,
    ref.genome = genome,
    trans.ranges = resolved_ranges,
    not.in.genome = not_in_genome,
    not.in.transcripts = not_in_transcripts,
    name.of.VCF = name_of_vcf
  )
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
