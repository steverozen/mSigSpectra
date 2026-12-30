#' Read transcript ranges from a GENCODE-derived CSV
#'
#' Reads a CSV with columns `chrom`, `start`, `end`, `strand`,
#' `Ensembl.gene.ID`, `gene.symbol` (1-based coordinates), orders the
#' chromosome factor canonically (1..22/19, X, Y), and returns a keyed
#' `data.table`.
#'
#' @param file Path to the transcript-range CSV file.
#'
#' @return A `data.table` keyed on `chrom`, `start`, `end`.
#'
#' @keywords internal
read_transcript_ranges <- function(file) {
  dt <- data.table::fread(file)
  data.table::setnames(dt, c(
    "chrom", "start", "end", "strand", "Ensembl.gene.ID", "gene.symbol"
  ))

  n_chroms <- length(unique(dt$chrom))
  chr_order <- if (n_chroms == 24L) {
    c(as.character(1:22), "X", "Y")
  } else if (n_chroms == 21L) {
    c(as.character(1:19), "X", "Y")
  } else {
    sort(unique(as.character(dt$chrom)))
  }

  dt$chrom <- factor(dt$chrom, chr_order, ordered = TRUE)
  data.table::setkeyv(dt, c("chrom", "start", "end"))
  dt
}

#' Infer transcript ranges for a reference genome
#'
#' If `trans_ranges` is supplied, it is returned unchanged. Otherwise,
#' returns the shipped transcript-ranges table for the given reference
#' genome (GRCh37 / GRCh38 / GRCm38).
#'
#' @param ref_genome A BSgenome object or a character identifier accepted by
#'   [normalize_genome_arg()].
#' @param trans_ranges Optional user-supplied transcript ranges.
#'
#' @return A `data.table` of transcript ranges, or `NULL` if no shipped
#'   table is available and none was supplied.
#'
#' @export
infer_trans_ranges <- function(ref_genome, trans_ranges = NULL) {
  if (!is.null(trans_ranges)) return(trans_ranges)
  if (is_grch37(ref_genome)) return(mSigSpectra::trans.ranges.GRCh37)
  if (is_grch38(ref_genome)) return(mSigSpectra::trans.ranges.GRCh38)
  if (is_grcm38(ref_genome)) return(mSigSpectra::trans.ranges.GRCm38)
  NULL
}

#' Is this reference genome GRCh37 (1000 Genomes hs37d5)?
#'
#' @param x A BSgenome object or a character identifier.
#'
#' @return A single logical value, `TRUE` if `x` identifies that genome,
#'   otherwise `FALSE`.
#'
#' @keywords internal
is_grch37 <- function(x) {
  if (is.null(x)) return(FALSE)
  normalize_genome_arg(x)@pkgname == "BSgenome.Hsapiens.1000genomes.hs37d5"
}

#' Is this reference genome GRCh38 (UCSC hg38)?
#'
#' @param x A BSgenome object or a character identifier.
#'
#' @return A single logical value, `TRUE` if `x` identifies that genome,
#'   otherwise `FALSE`.
#'
#' @keywords internal
is_grch38 <- function(x) {
  if (is.null(x)) return(FALSE)
  normalize_genome_arg(x)@pkgname == "BSgenome.Hsapiens.UCSC.hg38"
}

#' Is this reference genome GRCm38 (UCSC mm10)?
#'
#' @param x A BSgenome object or a character identifier.
#'
#' @return A single logical value, `TRUE` if `x` identifies that genome,
#'   otherwise `FALSE`.
#'
#' @keywords internal
is_grcm38 <- function(x) {
  if (is.null(x)) return(FALSE)
  normalize_genome_arg(x)@pkgname == "BSgenome.Mmusculus.UCSC.mm10"
}

# Defensive column-name collision handlers: if the input VCF already has
# columns that we are about to add, rename the originals with an `_old`
# suffix and warn.

rename_column_if_present <- function(df, col) {
  if (col %in% colnames(df)) {
    new_name <- paste0(col, "_old")
    colnames(df)[colnames(df) == col] <- new_name
    warning(
      'A column named "', col, '" in the VCF was renamed to "',
      new_name, '" to avoid conflict with a newly added column named "',
      col, '".'
    )
  }
  df
}

#' Annotate a VCF data frame with transcript strand information
#'
#' For each variant, finds the transcripts in `trans_ranges` that contain
#' its `POS`, via [GenomicRanges::findOverlaps()] with `type = "within"`,
#' and appends columns `trans.start.pos`, `trans.end.pos`, `trans.strand`,
#' `trans.Ensembl.gene.ID`, `trans.gene.symbol`, plus `bothstrand` (TRUE if
#' the variant falls in transcripts on both strands) and `count` (the
#' number of rows of the variant: the number of transcripts it falls in,
#' or 1 when it is in none).
#'
#' **A variant in more than one transcript gets one row per transcript**, so
#' the output can have more rows than `df`. The rows of one variant differ
#' only in the transcript columns, and each has its own transcript's
#' strand in `trans.strand`. So a variant with `bothstrand` TRUE has some
#' rows with `trans.strand` `"+"` and some with `"-"`. Count variants on
#' unique `CHROM`, `POS`, `REF` and `ALT`, not on rows. The functions that
#' build spectra ([vcf_to_sbs_catalog()], [vcf_to_dbs_catalog()] and
#' [vcf_to_id_catalog()]) remove these duplicates before counting, and
#' leave variants with `bothstrand` TRUE out of the stranded spectra.
#'
#' Only `POS` is matched against the transcripts: a variant is in a
#' transcript if and only if `POS` is between the transcript's start and end
#' (inclusive, in genomic coordinates, so the transcript's strand does not
#' matter). The other bases of the variant are not considered. For an indel,
#' `POS` is the base before the inserted or deleted bases (the "context
#' base" of the VCF), which is not itself mutated. So, for a deletion that
#' crosses a transcript boundary:
#'
#' * If `POS` is in the transcript, the deletion is in the transcript, even
#'   if all the deleted bases are outside it (`POS` is the transcript's last
#'   base).
#' * If `POS` is outside the transcript, the deletion is not in the
#'   transcript, even if all the deleted bases are inside it (`POS` is the
#'   base before the transcript's first base).
#'
#' Both cases are known problems: the result should depend on the inserted
#' or deleted bases, not on the context base, so the first case should not
#' count as in the transcript and the second should. Also, [annotate_id_vcf()]
#' calls this after left-aligning each indel, so `POS` is the context base
#' of the left-aligned indel, and left-alignment can move `POS` across a
#' transcript boundary. ICAMS has the same behavior. It is kept in this
#' version for consistency and will be fixed in a later release.
#'
#' The chromosome names of `df` are matched to those of the transcript
#' table with or without the prefix `chr`, and with `23` and `24` (human
#' genome) or `20` and `21` (mouse genome) read as X and Y.
#'
#' This function does not remove rows. A chromosome that the transcript
#' table does not have, such as the mitochondrial chromosome with the
#' tables of the package, stops it with an error. So does a `df` that has
#' two names of one chromosome, such as `23` and `X`. [annotate_id_vcf()]
#' and [annotate_sbs_or_dbs_vcf()] remove the rows on such chromosomes
#' before they call this function (see the section "Chromosome names" in
#' [annotate_id_vcf()]).
#'
#' If `trans_ranges` is `NULL` and no shipped table is available for the
#' given `ref_genome`, returns `df` as a `data.table` unchanged (no strand
#' columns added). If `df` has zero rows, it is returned as a `data.table`
#' without new columns.
#'
#' @param df A VCF as a `data.frame`, a `data.table` or a tibble, with columns
#'   `CHROM`, `POS`, `ALT`. It is converted to a
#'   `data.table`, and the table of the caller is not changed.
#' @param ref_genome A BSgenome object or a character identifier accepted by
#'   [normalize_genome_arg()].
#' @param trans_ranges Optional `data.table` of transcript ranges with
#'   columns `chrom`, `start`, `end`, `strand`, `Ensembl.gene.ID`,
#'   `gene.symbol`. If `NULL`, the shipped table for `ref_genome` is used.
#' @param name_of_vcf Optional VCF name used in warning/error messages.
#'
#' @return A `data.table` with the annotation columns added, with one row
#'   per transcript a variant falls in (see Details). A variant outside any
#'   transcript keeps one row, with `NA` in the transcript columns and
#'   `bothstrand` FALSE.
#'
#' @export
add_transcript_strand <- function(df, ref_genome, trans_ranges = NULL,
                                  name_of_vcf = NULL) {
  df <- as_vcf_data_table(df)
  if (nrow(df) == 0L) return(df)

  data.table::set(df, j = "CHROM", value = as.character(df$CHROM))

  trans_ranges <- infer_trans_ranges(ref_genome, trans_ranges)
  if (is.null(trans_ranges)) return(df)

  for (col in c("strand", "start", "end")) {
    df <- rename_column_if_present(df, col)
  }

  ref_genome <- normalize_genome_arg(ref_genome)

  new_chr_names <- check_and_fix_chrom_names_for_trans_ranges(
    trans.ranges = trans_ranges,
    vcf.df = df,
    ref.genome = ref_genome,
    name.of.VCF = name_of_vcf
  )
  trans_ranges <- data.table::copy(trans_ranges)
  trans_ranges$chrom <- new_chr_names

  query_gr <- GenomicRanges::GRanges(
    seqnames = df$CHROM,
    ranges = IRanges::IRanges(start = df$POS, end = df$POS)
  )
  subject_gr <- GenomicRanges::GRanges(
    seqnames = trans_ranges$chrom,
    ranges = IRanges::IRanges(start = trans_ranges$start,
                              end = trans_ranges$end)
  )
  hits <- GenomicRanges::findOverlaps(query_gr, subject_gr, type = "within")
  qi <- S4Vectors::queryHits(hits)
  si <- S4Vectors::subjectHits(hits)

  matched_dt <- data.table::as.data.table(df[qi, , drop = FALSE])
  matched_dt[, `:=`(
    .orig_row       = qi,
    POS2            = df$POS[qi],
    chrom.y         = as.character(trans_ranges$chrom[si]),
    start           = trans_ranges$start[si],
    end             = trans_ranges$end[si],
    strand          = trans_ranges$strand[si],
    Ensembl.gene.ID = trans_ranges$Ensembl.gene.ID[si],
    gene.symbol     = trans_ranges$gene.symbol[si]
  )]

  unmatched_idx <- setdiff(seq_len(nrow(df)), qi)
  if (length(unmatched_idx) > 0L) {
    unmatched_dt <- data.table::as.data.table(df[unmatched_idx, , drop = FALSE])
    unmatched_dt[, `:=`(.orig_row = unmatched_idx, POS2 = df$POS[unmatched_idx])]
    dt <- data.table::rbindlist(list(matched_dt, unmatched_dt), fill = TRUE)
  } else {
    dt <- matched_dt
  }
  data.table::setorder(dt, .orig_row)
  dt[, .orig_row := NULL]

  # A variant is CHROM, POS, REF and ALT. REF is not a required column, so
  # it is used only when it is there. Without REF, two deletions of
  # different lengths at one position, which have the same ALT, were
  # counted together, and count was twice the number of transcripts (fixed
  # in 0.1.4).
  variant_cols <- intersect(c("CHROM", "POS", "REF", "ALT"), names(dt))
  dt[, bothstrand := ("+" %in% strand) && ("-" %in% strand),
     by = variant_cols]
  dt[, count := .N, by = variant_cols]

  dt[strand == "-", c("end", "start") := .(start, end)]

  df_colnames <- colnames(df)
  trans_colnames <- setdiff(
    c("start", "end", "strand", "Ensembl.gene.ID", "gene.symbol"),
    df_colnames
  )
  data.table::setcolorder(
    dt,
    neworder = c(df_colnames, trans_colnames, "POS2", "chrom.y",
                 "bothstrand", "count")
  )

  data.table::setnames(
    dt,
    old = c("start", "end", "strand", "Ensembl.gene.ID", "gene.symbol"),
    new = c("trans.start.pos", "trans.end.pos", "trans.strand",
            "trans.Ensembl.gene.ID", "trans.gene.symbol")
  )

  dt[, chrom.y := NULL]
  dt
}
