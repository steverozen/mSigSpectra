# Inverses of change_89_type_ids_to_open_intervals() and
# change_476_type_ids_to_open_intervals(), for relabeling current output back
# to the closed-interval spelling used by Koh et al. and by spectra built
# before mSigSpectra 0.1.4 (Steve, 2026-12-28). Needed to line a new spectrum
# up with stored or published numbers; the open-interval spelling is the
# canonical one and is what catalog_row_order() uses.

.closed_interval_89_map <- c(
  "Ins(2,):R(5,)"         = "Ins(2,):R(5,9)",
  "Ins(C):R(7,)"          = "Ins(C):R(7,9)",
  "[Del(T):R(8,)]"        = "[Del(T):R(8,9)]",
  "[Ins(T):R(8,)]"        = "[Ins(T):R(8,9)]",
  "Del(2,):U(1,2):R(5,)"  = "Del(2,):U(1,2):R(5,9)",
  "Del(3,):U(3,):R(3,)"   = "Del(3,):U(3,):R(3,9)",
  "Del(C):R(6,)"          = "Del(C):R(6,9)"
)

.apply_fixed_map <- function(x, map) {
  for (i in seq_along(map)) {
    x <- gsub(names(map)[i], map[[i]], x = x, fixed = TRUE)
  }
  x
}

#' Rewrite 89-category class strings in the closed-interval convention
#'
#' @description The inverse of
#'   \code{\link{change_89_type_ids_to_open_intervals}}. Rewrites open-ended
#'   repeat-count suffixes such as \code{":R(5,)"} as the bounded form
#'   \code{":R(5,9)"} that Koh et al. use, and that spectra built before
#'   mSigSpectra 0.1.4 carry. Use it to compare a current spectrum with stored
#'   or published numbers. The open form is canonical: it is what
#'   \code{\link{catalog_row_order}} holds, and what the functions that
#'   build spectra require.
#'
#' @param type_89_indel_type_identifiers Character vector of 89-category class
#'   strings.
#'
#' @return Character vector the same length as the input.
#'
#' @examples
#' change_89_type_ids_to_closed_intervals(c("Del(C):R(6,)", "Ins(C):R(7,)"))
#'
#' @export
change_89_type_ids_to_closed_intervals <- function(
  type_89_indel_type_identifiers
) {
  .apply_fixed_map(type_89_indel_type_identifiers, .closed_interval_89_map)
}

#' Rewrite 476-category class strings in the closed-interval convention
#'
#' @description The inverse of
#'   \code{\link{change_476_type_ids_to_open_intervals}}. Rewrites open-ended
#'   repeat-count suffixes such as \code{":R(5,)"} as the bounded form
#'   \code{":R(5,9)"} that spectra built before mSigSpectra 0.1.4 carry, and
#'   that \code{liu_et_al_476_spectra.tsv} uses. Use it to compare a current
#'   spectrum with stored or published numbers. The open form is canonical.
#'
#' @param type_476_indel_type_identifiers Character vector of 476-category
#'   class strings.
#'
#' @return Character vector the same length as the input.
#'
#' @examples
#' change_476_type_ids_to_closed_intervals(c("Del2:U1:R(5,)", "Del(6,):U1:R(7,)"))
#'
#' @export
change_476_type_ids_to_closed_intervals <- function(
  type_476_indel_type_identifiers
) {
  # The exact inverse of change_476_type_ids_to_open_intervals(), which is
  # gsub(":R\\((.),9\\)$", ":R(\\1,)"): anchored at the end of the string and
  # matching a single digit, so it touches only the top repeat bin of a
  # multi-base class and leaves "R(9,)" in a single-base class alone.
  gsub(
    ":R\\((.),\\)$", ":R(\\1,9)",
    x = type_476_indel_type_identifiers
  )
}
