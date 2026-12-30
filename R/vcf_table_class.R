#' Convert a VCF table to a data.table that the caller's table does not share
#'
#' Every exported function that takes a VCF as a table calls this function
#' first (Steve, 2026-12-29). A caller can then pass a `data.frame`, a
#' `data.table` or a tibble, the code after the call can use `data.table`
#' syntax, and every VCF table that the package returns is a `data.table`.
#'
#' A `data.table` can be changed in place, with `:=` or [data.table::set()].
#' The table returned here is a copy, so code that changes it in place does
#' not change the table of the caller. [data.table::as.data.table()] alone
#' does not ensure that for a `data.table`: it returns a table that shares
#' its columns with its argument, and in older versions of the data.table
#' package it returned its argument.
#'
#' @param vcf A `data.frame`, a `data.table` or a tibble.
#'
#' @return A `data.table` with the rows and columns of `vcf`. Row names are
#'   not kept.
#'
#' @keywords internal
as_vcf_data_table <- function(vcf) {
  if (data.table::is.data.table(vcf)) {
    return(data.table::copy(vcf))
  }
  data.table::as.data.table(vcf)
}
