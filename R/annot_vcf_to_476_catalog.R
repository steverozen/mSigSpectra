#' Convert an annotated indel VCF to a Koh 476-category spectrum
#'
#' @description Take an annotated indel VCF data frame (with columns
#'   \code{Koh_476} and \code{R} as produced by indel classification
#'   functions) and produce a single-column data frame of mutation counts
#'   in the 476-category Koh classification scheme.
#'
#' @details
#' The function:
#' \enumerate{
#'   \item Optionally filters to PASS variants.
#'   \item Counts each variant once. A variant is identified by
#'     \code{CHROM}, \code{POS}, \code{REF} and \code{ALT}, so two
#'     different indels at one position are both counted, and a message
#'     lists such positions. See the section "Two variants at one
#'     position" in \code{\link{vcf_to_id_catalog}}.
#'   \item Checks that every \code{Koh_476} class string is one of
#'     \code{catalog_row_order()$ID476}, and stops if not. Annotation
#'     produced by older code, or under the closed-interval convention
#'     (\code{"R(5,9)"} rather than \code{"R(5,)"}), fails here. Convert
#'     it with \code{\link{change_476_type_ids_to_open_intervals}}, or
#'     re-annotate the VCF.
#'   \item Tallies counts per Koh 476 category and returns a data frame
#'     with one row per category (using
#'     \code{catalog_row_order()$ID476}).
#' }
#'
#' @param annot_vcf A \code{data.frame}, a \code{data.table} or a tibble
#'   (the table of the caller is not changed) with at least columns
#'   \code{CHROM}, \code{POS}, \code{ALT}, \code{Koh_476}, and
#'   \code{R} (repeat count). \code{REF} is used to tell variants apart
#'   when it is present. If \code{FILTER_PASS} is \code{TRUE},
#'   a \code{FILTER} column is also required.
#'
#' @param sample_id A character string used as the column name in the
#'   returned data frame.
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
#' @param clip_le_9 Only keep variants with "R" <= 9, to approximate
#'   PCAWG indel calling. `R` is the column of that name in the
#'   annotated VCF, the number of copies of the shortest repeat unit. The
#'   row names are the same for both values. With `TRUE`, a row whose repeat
#'   count is open-ended, such as `Del(C):R(6,)` or `DEL:C:1:5+`, therefore
#'   holds only the indels in repeats of up to 9 units. A few other rows
#'   lose indels too, mostly in the COSMIC_83 scheme, whose row names count
#'   copies of the whole deleted or inserted sequence: a deletion of `AA`
#'   from a run of ten `A`s is in the row `DEL:repeats:2:4` and has
#'   `R = 10`. The spectrum does not record which value was used, so it is
#'   up to the user to keep track of it, and of other clipping applied to
#'   the VCF beforehand.
#'
#' @param do_message If \code{TRUE}, emit diagnostic messages showing
#'   row counts at each processing step.
#'
#' @return A single-column data frame with 476 rows (one per Koh
#'   category) and integer mutation counts. Row names are the Koh 476
#'   category strings; the column name is \code{sample_id}.
#'
#'   Two attributes record what the spectrum excluded:
#'   \code{n_uncategorized}, the number of variants dropped because the
#'   categorizer could not classify them, and \code{uncategorized_types}, the
#'   distinct sentinel class strings they carried, such as
#'   \code{"Context_too_short"}. Both are set on every return value, so a
#'   cohort build can total the discards per sample rather than reading
#'   \code{\link{message}} output.
#'
#' @export
annot_vcf_to_476_catalog <- function(
  annot_vcf,
  sample_id = "no_sample_id_provided",
  FILTER_PASS = TRUE,
  do_message = FALSE,
  clip_le_9 = TRUE
) {
  # Tally of variants excluded because the categorizer could not classify
  # them. Stamped onto every return value, so a cohort build can total the
  # discards per sample instead of scraping message() output from stderr
  # (Steve, 2026-12-28).
  n_uncat <- 0L
  uncat_types <- character(0)

  with_uncat_attrs <- function(x) {
    attr(x, "n_uncategorized") <- n_uncat
    attr(x, "uncategorized_types") <- uncat_types
    x
  }

  zero_catalog <- function() {
    rn <- catalog_row_order()$ID476
    m <- data.frame(x = rep(0L, length(rn)), row.names = rn)
    colnames(m) <- sample_id
    with_uncat_attrs(m)
  }

  annot_vcf <- as_vcf_data_table(annot_vcf)
  if (nrow(annot_vcf) == 0) {
    return(zero_catalog())
  }

  cleaner_vcf <- quick_check_vcf(annot_vcf, FILTER_PASS, do_message)

  if (nrow(cleaner_vcf) == 0) {
    return(zero_catalog())
  }

  dt <- data.table::as.data.table(cleaner_vcf)

  # This used to rewrite single-base class strings such as "A[Ins(T):R9]G" to
  # "A[Ins(T):R(9,)]G" in place. That correction was incomplete and silent: it
  # matched only Del(T), Del(C), Ins(C) and Ins(T), so closed-interval strings
  # such as "Del2:U1:R(5,9)" reached the join below, matched no spectrum row,
  # and were discarded with no warning and no count. On PCAWG breast that lost
  # 2.41% of the variants, concentrated in the multi-base repeat channels
  # (Steve, 2026-12-28). gen_476_type_string() with open_interval_format = TRUE
  # now emits "R(9,)" and "R(5,)" directly, so a class string outside
  # catalog_row_order()$ID476 means the input was annotated by older code or
  # under the closed-interval convention. Refuse such input instead of
  # patching part of it: convert the strings with
  # change_476_type_ids_to_open_intervals(), or re-annotate the VCF.
  # Variants the categorizer could not classify carry a sentinel string such
  # as "Context_too_short". Those are excluded from the spectrum by design, but
  # count them and say so, rather than letting the join below discard them in
  # silence.
  uncat <- is_uncategorized_type(dt$Koh_476)
  n_uncat <- sum(uncat)
  if (n_uncat > 0L) {
    uncat_types <- unique(dt$Koh_476[uncat])
    message(
      "excluding ", n_uncat, " uncategorized variant(s) from the spectrum for ",
      sample_id, ": ",
      paste(uncat_types, collapse = "; ")
    )
    dt <- dt[!uncat]
  }
  if (nrow(dt) == 0) {
    return(zero_catalog())
  }

  # Every remaining class string must be one the spectrum has a row for. A
  # string outside catalog_row_order()$ID476 means the input was annotated by
  # older code or under the closed-interval convention ("R(5,9)" rather than
  # "R(5,)"). The join below would discard it with no warning and no count,
  # which cost 2.41% of the variants on PCAWG breast (Steve, 2026-12-28).
  # Refuse such input instead of patching part of it.
  check_type_strings(
    dt$Koh_476,
    catalog_row_order()$ID476,
    column_name = "Koh_476",
    row_order_name = "ID476",
    to_open_intervals = change_476_type_ids_to_open_intervals,
    converter_name = "change_476_type_ids_to_open_intervals",
    sample_id = sample_id
  )

  update_type_strings <- dt

  if (do_message) {
    message(
      "num PASS && unique rows after updating type string = ",
      nrow(update_type_strings)
    )
  }

  if (nrow(update_type_strings) == 0) {
    return(zero_catalog())
  }

  # Replaced dplyr with data.table for performance:
  # if (clip_le_9) {
  #   update_type_strings <- dplyr::filter(update_type_strings, R <= 9)
  # }
  if (clip_le_9) {
    update_type_strings <- update_type_strings[R <= 9]
    if (do_message) {
      message(
        "num rows after R <= 9 filter = ",
        nrow(update_type_strings)
      )
    }
  }

  # Replaced dplyr with data.table for performance:
  # update_type_strings %>%
  #   dplyr::count(Koh_476) -> compacted_vcf
  compacted_vcf <- update_type_strings[, .N, by = Koh_476]

  if (do_message) {
    message("num PASS && unique mutations = ", sum(compacted_vcf$N))
  }

  # Replaced dplyr with data.table for performance:
  # data.table::data.table(Koh_476 = catalog_row_order()$ID476) %>%
  #   dplyr::left_join(compacted_vcf, by = "Koh_476") %>%
  #   mutate(n = if_else(is.na(n), 0L, n)) -> almost
  all_cats <- data.table::data.table(
    Koh_476 = catalog_row_order()$ID476
  )
  almost <- compacted_vcf[all_cats, on = "Koh_476"]
  data.table::setnafill(almost, fill = 0L, cols = "N")

  # The line above is a right join on all_cats, so a count whose Koh_476 is
  # absent from the spectrum row order is dropped from the result rather than
  # reported. The stopifnot on the class strings should already have caught
  # that, but assert the arithmetic too: the spectrum must account for every
  # variant that survived filtering.
  dropped_by_join <- sum(compacted_vcf$N) - sum(almost$N)
  do.call(
    stopifnot,
    stats::setNames(
      list(dropped_by_join == 0L),
      paste0(
        "in ", sample_id, ", the join lost ", dropped_by_join,
        " of ", sum(compacted_vcf$N),
        " counted variant(s), because these class string(s) are not rows of ",
        "catalog_row_order()$ID476: ",
        paste(
          utils::head(
            setdiff(compacted_vcf$Koh_476, all_cats$Koh_476), 10
          ),
          collapse = ", "
        )
      )
    )
  )

  almost <- as.data.frame(almost)
  rownames(almost) <- almost$Koh_476
  colnames(almost)[colnames(almost) == "N"] <- sample_id

  with_uncat_attrs(almost[, "Koh_476" != colnames(almost), drop = FALSE])
}
