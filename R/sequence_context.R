#' Add flanking sequence context to a VCF data frame
#'
#' Extracts `seq_context_width` bases upstream and downstream of each variant
#' position from the reference genome and attaches them as a new column
#' named `seq.<N>bases` where `N = 2 * seq_context_width + 1`.
#'
#' The chromosome names of `df` are matched to the sequences of the genome
#' as the table in the section "Chromosome names" of [annotate_id_vcf()]
#' shows, so `1` and `chr1` are both accepted.
#'
#' This function does not remove rows, unlike [annotate_sbs_or_dbs_vcf()],
#' which calls it after removing the rows that cannot be annotated:
#'
#' * A chromosome that the genome does not have stops the function with an
#'   error.
#' * A position within `seq_context_width` bases of the first or last base
#'   of its chromosome stops the function with an error from
#'   [BSgenome::getSeq()], because the window does not fit.
#' * A row on a sequence of the genome that is not an autosome, X or Y,
#'   such as the mitochondrial chromosome, is given its context like the
#'   others.
#'
#' @param df A VCF as a `data.frame`, a `data.table` or a tibble, with columns
#'   `CHROM` and `POS`. It is converted to a
#'   `data.table`, and the table of the caller is not changed.
#' @param ref_genome A BSgenome object or a character identifier accepted by
#'   [normalize_genome_arg()].
#' @param seq_context_width Number of flanking bases on each side. A width
#'   of 10 gives a window of 21 bases.
#' @param name_of_vcf Optional VCF name used in warning/error messages.
#'
#' @return `df` as a `data.table` with an added character column
#'   `seq.<N>bases`.
#'
#' @export
add_seq_context <- function(df, ref_genome, seq_context_width = 10,
                            name_of_vcf = NULL) {
  df <- as_vcf_data_table(df)
  if (nrow(df) == 0L) return(df)

  ref_genome <- normalize_genome_arg(ref_genome)

  chr_names <- check_and_fix_chrom_names(
    vcf.df = df,
    ref.genome = ref_genome,
    name.of.VCF = name_of_vcf
  )

  ranges <- GenomicRanges::GRanges(
    chr_names,
    IRanges::IRanges(
      start = df$POS - seq_context_width,
      end   = df$POS + seq_context_width
    )
  )

  extracted <- BSgenome::getSeq(ref_genome, ranges, as.character = TRUE)
  col <- paste0("seq.", 2L * seq_context_width + 1L, "bases")
  data.table::set(df, j = col, value = extracted)
  df
}
