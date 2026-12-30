# Sentinel class strings that categorize_1_justified_indel() and the
# gen_*_type_string() functions return in place of a real category, for a
# variant they cannot classify. They are deliberately not in
# catalog_row_order(), so a spectrum must exclude them, but it must also report
# how many it excluded rather than letting them vanish in a join
# (Steve, 2026-12-28).
.uncategorized_pattern <-
  "^Context_too_short$|^Cannot categorize indel (of|preceded by|followed by) "

#' Which class strings mark a variant that could not be categorized
#'
#' @param x Character vector of class strings, such as a \code{Koh_476},
#'   \code{Koh_89} or \code{COSMIC_83} column.
#'
#' @return Logical vector, \code{TRUE} where the string is a sentinel for an
#'   uncategorized variant rather than a real mutation class.
#'
#' @keywords internal
is_uncategorized_type <- function(x) {
  grepl(.uncategorized_pattern, x)
}
