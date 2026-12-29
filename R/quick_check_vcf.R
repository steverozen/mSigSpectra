#' Filter, deduplicate, and check an annotated indel VCF
#'
#' Helper used by \code{\link{annot_vcf_to_83_catalog}},
#' \code{\link{annot_vcf_to_89_catalog}}, and
#' \code{\link{annot_vcf_to_476_catalog}} to perform shared
#' preprocessing: rename \code{#CHROM} to \code{CHROM}, optionally
#' filter to PASS variants, warn about positions with differing ALT
#' alleles, and deduplicate by position.
#'
#' @param annot_vcf A data frame with at least columns
#'   \code{CHROM} (or \code{#CHROM}), \code{POS}, and \code{ALT}.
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
#' @return A data frame deduplicated by position, with a \code{pos_id}
#'   column added.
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
    # empty catalog for them (Steve, 2026-12-28). Say so rather than let a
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

  # Replaced dplyr with data.table for performance:
  # vcf_with_pos_id %>%
  #   group_by(pos_id) %>%
  #   filter(dplyr::n_distinct(ALT) > 1) %>%
  #   dplyr::select(pos_id, REF, ALT) -> multiple_alts
  n_alts <- vcf_with_pos_id[, .(n_alt = data.table::uniqueN(ALT)), by = pos_id]
  multi_pos <- n_alts[n_alt > 1, pos_id]
  multiple_alts <- vcf_with_pos_id[pos_id %in% multi_pos, .(pos_id, REF, ALT)]

  if (nrow(multiple_alts) > 0) {
    max_show <- 20L
    shown <- head(multiple_alts, max_show)
    listing <- paste(
      sprintf("%s REF=%s ALT=%s", shown$pos_id, shown$REF, shown$ALT),
      collapse = "; "
    )
    if (nrow(multiple_alts) > max_show) {
      listing <- paste0(
        listing, "; ... (", nrow(multiple_alts) - max_show, " more)"
      )
    }
    warning(
      "Differences in 'ALT'; only 1 ALT value chosen arbitrarily at ",
      "the following positions: ", listing
    )
  }

  # Replaced dplyr with data.table for performance:
  # vcf_with_pos_id %>% dplyr::distinct(pos_id, .keep_all = TRUE) -> cleaner_vcf
  cleaner_vcf <- as.data.frame(unique(vcf_with_pos_id, by = "pos_id"))
  if (do_message) {
    message("num PASS && unique rows = ", nrow(cleaner_vcf))
  }

  cleaner_vcf
}
