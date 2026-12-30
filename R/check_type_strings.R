# Diagnose class strings that are not rows of a spectrum's row order, and stop
# with a message that says which of two different problems it is
# (Steve, 2026-12-28):
#
#   1. Strings from the closed-interval convention, such as "Del2:U1:R(5,9)"
#      where the row order has "Del2:U1:R(5,)". These name real categories and
#      convert cleanly, so the message says to convert or re-annotate.
#   2. Strings that match no category under either convention. These cannot be
#      categorized now, so the message reports them as unexpected and does not
#      suggest a conversion that would not help.
#
# A string in group 1 whose open form is ALSO present in the same input is
# reported separately: the input mixes the two conventions, which conversion
# would silently merge, and which usually means two annotation runs were
# combined.

format_label_list <- function(x, n_show = 10L) {
  shown <- paste(utils::head(x, n_show), collapse = ", ")
  if (length(x) > n_show) {
    paste0(shown, " (and ", length(x) - n_show, " more)")
  } else {
    shown
  }
}

#' Stop if class strings are not rows of the spectrum row order
#'
#' @param type_strings Character vector of class strings from the input, such
#'   as a \code{Koh_476}, \code{Koh_89} or \code{COSMIC_83} column.
#'
#' @param row_order Character vector of the spectrum's canonical class strings,
#'   from \code{\link{catalog_row_order}}.
#'
#' @param column_name Name of the column holding \code{type_strings}, used in
#'   the error message.
#'
#' @param row_order_name Name of the \code{catalog_row_order()} element, used
#'   in the error message.
#'
#' @param to_open_intervals Function converting closed-interval class strings
#'   to the open-interval convention, or \code{NULL} for a classification that
#'   has no such convention, such as COSMIC 83.
#'
#' @param converter_name Name of \code{to_open_intervals}, used in the error
#'   message.
#'
#' @param sample_id Sample identifier, used in the error message.
#'
#' @return Invisibly \code{TRUE}. Called for the error it raises.
#'
#' @keywords internal
check_type_strings <- function(type_strings,
                               row_order,
                               column_name,
                               row_order_name,
                               to_open_intervals = NULL,
                               converter_name = NULL,
                               sample_id = "this sample") {
  unknown <- setdiff(type_strings, row_order)
  if (length(unknown) == 0L) {
    return(invisible(TRUE))
  }

  if (is.null(to_open_intervals)) {
    convertible <- character(0)
    unexpected <- unknown
  } else {
    converted <- to_open_intervals(unknown)
    ok <- converted %in% row_order & converted != unknown
    convertible <- unknown[ok]
    unexpected <- unknown[!ok]
    # Those whose open form is already present in the same input.
    mixed <- convertible[to_open_intervals(convertible) %in% type_strings]
    convertible <- setdiff(convertible, mixed)
  }
  if (is.null(to_open_intervals)) {
    mixed <- character(0)
  }

  parts <- character(0)
  if (length(convertible) > 0L) {
    parts <- c(parts, paste0(
      length(convertible), " closed-interval class string(s) that must move to ",
      "the open-interval convention, so convert with ", converter_name,
      "() or re-annotate the VCF: ", format_label_list(convertible)
    ))
  }
  if (length(mixed) > 0L) {
    parts <- c(parts, paste0(
      length(mixed), " class string(s) whose open-interval form is ALSO ",
      "present in this input, so it mixes the two conventions and converting ",
      "would merge them. Find out why before trusting the counts: ",
      format_label_list(mixed)
    ))
  }
  if (length(unexpected) > 0L) {
    parts <- c(parts, paste0(
      length(unexpected), " class string(s) that match no category under ",
      "either convention and cannot be categorized now: ",
      format_label_list(unexpected)
    ))
  }

  do.call(
    stopifnot,
    stats::setNames(
      list(FALSE),
      paste0(
        "in ", sample_id, ", ", column_name, " holds ", length(unknown),
        " class string(s) that are not rows of catalog_row_order()$",
        row_order_name, ". ",
        paste(parts, collapse = " ")
      )
    )
  )
}
