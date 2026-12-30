#' Filter, deduplicate, and check an annotated indel VCF
#'
#' Helper used by \code{\link{annot_vcf_to_83_catalog}},
#' \code{\link{annot_vcf_to_89_catalog}}, and
#' \code{\link{annot_vcf_to_476_catalog}} to perform shared
#' preprocessing: rename \code{#CHROM} to \code{CHROM}, optionally
#' filter to PASS variants, remove repeated rows of one variant, and report
#' positions that have more than one distinct variant.
#'
#' @details
#' A variant is identified by \code{CHROM}, \code{POS}, \code{REF} and
#' \code{ALT}. Rows that agree on all four are one variant and are counted
#' once. \code{\link{annotate_id_vcf}} produces such rows when a variant is in
#' more than one transcript.
#'
#' Rows that share \code{CHROM} and \code{POS} but differ in \code{REF} or
#' \code{ALT} are different variants, and all of them are kept. A message
#' lists the positions. See the section "Two variants at one position" in
#' \code{\link{vcf_to_id_catalog}}. Before version 0.1.4 this function kept
#' one row per \code{CHROM} and \code{POS}, so the second indel at a position
#' was left out of the spectrum.
#'
#' @param annot_vcf A data frame with at least columns
#'   \code{CHROM} (or \code{#CHROM}), \code{POS}, and \code{ALT}.
#'   \code{REF} is used to tell variants apart when it is present, as it is
#'   in the output of \code{\link{annotate_id_vcf}}.
#'   If \code{FILTER_PASS} is \code{TRUE}, a \code{FILTER} column
#'   is also required.
#'
#' @param FILTER_PASS If \code{TRUE}, retain only rows where the
#'   \code{FILTER} column equals the literal string \code{"PASS"}, and warn
#'   if that keeps no rows at all. This is stricter than
#'   \code{\link{read_vcf}}, whose \code{filter = TRUE} also accepts
#'   \code{"."} and \code{""}. Callers differ: Strelka and Mutect write
#'   \code{"PASS"}, while Freebayes and the PCAWG consensus pipeline write
#'   \code{"."}, so \code{TRUE} discards every row of a PCAWG VCF. Use
#'   \code{FALSE} when the variants have already been filtered, or when the
#'   caller does not use \code{"PASS"}.
#'
#' @param do_message If \code{TRUE}, emit diagnostic messages showing
#'   row counts at each processing step.
#'
#' @return A data frame with one row per distinct variant, with a
#'   \code{pos_id} column (\code{CHROM} and \code{POS} joined by
#'   \code{"-"}) added.
#'
#' @importFrom utils head
#'
#' @keywords internal
quick_check_vcf <- function(
  annot_vcf,
  FILTER_PASS = FALSE,
  do_message = FALSE
) {
  if (colnames(annot_vcf)[1] == "#CHROM") {
    colnames(annot_vcf)[1] <- "CHROM"
  }

  if (do_message) {
    message("initial annot_vcf rows = ", nrow(annot_vcf))
  }

  # Replaced dplyr with data.table for performance:
  # if (FILTER_PASS) {
  #   annot_vcf %>%
  #     filter(FILTER == "PASS") -> annot_vcf
  # }
  if (FILTER_PASS) {
    dt <- data.table::as.data.table(annot_vcf)
    n_before <- nrow(dt)
    annot_vcf <- as.data.frame(dt[FILTER == "PASS"])
    # Many callers do not write the literal "PASS". PCAWG consensus VCFs put
    # "." in FILTER for every row, so FILTER_PASS = TRUE silently returns an
    # empty spectrum for them (Steve, 2026-12-28). Say so rather than let a
    # caller read zeros as "this sample has no indels".
    if (n_before > 0L && nrow(annot_vcf) == 0L) {
      warning(
        "FILTER_PASS = TRUE kept 0 of ", n_before,
        " rows, because no row has FILTER == \"PASS\". The FILTER value(s) ",
        "present are: ",
        paste(utils::head(unique(as.character(dt$FILTER)), 10), collapse = ", "),
        ". Check whether this VCF uses that convention: callers such as the ",
        "PCAWG consensus pipeline write \".\" for every variant, and for ",
        "those FILTER_PASS = FALSE is the right setting."
      )
    }
  }

  if (do_message) {
    message("num PASS rows = ", nrow(annot_vcf))
  }

  # Replaced dplyr with data.table for performance:
  # annot_vcf %>%
  #   dplyr::mutate(pos_id = paste0(CHROM, "-", POS)) -> vcf_with_pos_id
  dt <- data.table::as.data.table(annot_vcf)
  dt[, pos_id := paste0(CHROM, "-", POS)]
  vcf_with_pos_id <- dt

  # A variant is CHROM, POS, REF and ALT. REF is not a required column, so use
  # it only when it is there.
  variant_cols <- intersect(
    c("CHROM", "POS", "REF", "ALT"),
    names(vcf_with_pos_id)
  )

  # Remove repeated rows of one variant. annotate_id_vcf() gives a variant in
  # more than one transcript one row per transcript.
  cleaner_dt <- unique(vcf_with_pos_id, by = variant_cols)

  # Rows that share CHROM and POS but differ in REF or ALT are different
  # variants, and all of them are kept. A VCF writes an indel in a repeat at
  # the base to the left of the repeat, so a 1 bp insertion and a 1 bp
  # deletion in one homopolymer have the same POS. Until 0.1.4 this function
  # kept one row per pos_id, which left the second indel out of the spectrum:
  # 554 indels in the 560 breast cancer genomes of Nik-Zainal et al. (2016),
  # in 9 tumors (Steve, 2026-12-28). Say which positions these are, so that
  # a user can look at them.
  n_variants <- cleaner_dt[, .(n_alt = .N), by = pos_id]
  multi_pos <- n_variants[n_alt > 1, pos_id]

  if (length(multi_pos) > 0) {
    shared <- cleaner_dt[pos_id %in% multi_pos]
    max_show <- 20L
    shown <- head(shared, max_show)
    listing <- paste(
      if ("REF" %in% names(shown)) {
        sprintf("%s REF=%s ALT=%s", shown$pos_id, shown$REF, shown$ALT)
      } else {
        sprintf("%s ALT=%s", shown$pos_id, shown$ALT)
      },
      collapse = ", "
    )
    if (nrow(shared) > max_show) {
      listing <- paste0(
        listing, ", ... (", nrow(shared) - max_show, " more rows)"
      )
    }
    message(
      length(multi_pos),
      ifelse(length(multi_pos) == 1L, " position has", " positions have"),
      " more than one distinct variant. All of them are kept and counted: ",
      listing
    )
  }

  cleaner_vcf <- as.data.frame(cleaner_dt)
  if (do_message) {
    message("num PASS && unique rows = ", nrow(cleaner_vcf))
  }

  cleaner_vcf
}
