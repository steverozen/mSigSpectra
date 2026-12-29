#' Split VCF rows that list more than one ALT allele
#'
#' A VCF can write two or more alternative alleles at one position on one
#' row, separated by commas in `ALT` (`REF = "G"`, `ALT = "A,C"`), or on one
#' row per allele. Both describe the same calls. This function turns the
#' first form into the second, so that the rest of the package sees one
#' allele per row and both forms give the same catalogs.
#'
#' The new rows take the place of the row they came from, in the order in
#' which the alleles were listed. The other columns are copied to each new
#' row unchanged, so a per-allele field in `INFO` or in a sample column
#' still lists all the alleles.
#'
#' An allele of a multi-allele row that is not a nucleotide sequence, such as
#' `*` (a deletion that spans the position) or a symbolic allele such as
#' `<DEL>`, is not a mutation that the package can classify. It is removed
#' and returned in `discarded.variants`.
#'
#' @param vcf A VCF as a data.frame / data.table with an `ALT` column.
#' @param name_of_vcf Optional name, used in the message.
#'
#' @return A list with element `df`, a `data.table` with one ALT allele per
#'   row, and, only when an allele was removed, element
#'   `discarded.variants`, a `data.table` of the removed rows with an added
#'   character column `discarded.reason`.
#'
#' @keywords internal
expand_multi_allele_rows <- function(vcf, name_of_vcf = NULL) {
  vcf <- data.table::as.data.table(vcf)
  multi <- grepl(",", vcf$ALT, fixed = TRUE)
  if (!any(multi)) {
    return(list(df = vcf))
  }

  # One element per input row: the row's alleles. A row without a comma keeps
  # its ALT as it is, including NA and the empty string.
  alleles <- as.list(vcf$ALT)
  alleles[multi] <- strsplit(vcf$ALT[multi], ",", fixed = TRUE)
  n_alleles <- lengths(alleles)

  out <- vcf[rep(seq_len(nrow(vcf)), n_alleles)]
  data.table::set(out, j = "ALT", value = unlist(alleles))
  from_multi <- rep(multi, n_alleles)

  message(
    sum(multi), ifelse(sum(multi) == 1L, " row", " rows"),
    ifelse(is.null(name_of_vcf), "", paste0(" of VCF ", dQuote(name_of_vcf))),
    ifelse(sum(multi) == 1L, " lists", " list"),
    " more than one ALT allele and ",
    ifelse(sum(multi) == 1L, "was", "were"),
    " split into one row per allele."
  )

  not_sequence <- from_multi & !grepl("^[ACGTNacgtn]+$", out$ALT)
  if (!any(not_sequence)) {
    return(list(df = out))
  }
  discarded <- out[not_sequence]
  discarded$discarded.reason <-
    "ALT allele of a multi-allele row is not a nucleotide sequence"
  list(df = out[!not_sequence], discarded.variants = discarded)
}
