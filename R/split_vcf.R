#' Split a mixed-mutation VCF into SBS / DBS / ID sub-tables
#'
#' Classifies each row by `REF`/`ALT` length alone:
#' * SBS (single base substitution): `nchar(REF) == 1 && nchar(ALT) == 1`
#' * DBS (double base substitution): `nchar(REF) == 2 && nchar(ALT) == 2`
#' * ID (indel):                     `nchar(REF) != nchar(ALT)`
#' * Other (e.g. 3+bp substitutions): discarded with a recorded reason.
#'
#' A row that lists more than one `ALT` allele, separated by commas
#' (`REF = "G"`, `ALT = "A,C"`), is first split into one row per allele, with
#' a message, and each allele is then classified on its own. The result is
#' the same as when the alleles are on separate rows. The other columns are
#' copied to each new row unchanged. Each allele of a split row is rewritten
#' without the bases that it shares with `REF`, because the row has one
#' `REF` for all its alleles: `REF = "GA"`, `ALT = "G,TA"` becomes the
#' deletion `GA` to `G` and the single base substitution `G` to `T`, not a
#' doublet substitution `GA` to `TA` (see [expand_multi_allele_rows()]). An
#' allele of such a row that is not a nucleotide sequence, such as `*`, is
#' discarded with a recorded reason.
#' Before version 0.1.4 a row with several alleles was treated as an indel,
#' because `REF` and `ALT` differ in length, and [annotate_id_vcf()] then
#' discarded it.
#'
#' A row with one allele can also be written with bases that `REF` and `ALT`
#' share, such as `REF = "CAA"`, `ALT = "CA"` or `REF = "TA"`, `ALT = "TT"`.
#' It is rewritten in the same way, with a message, when that makes it a
#' single base substitution, a doublet substitution or a plain indel, and is
#' then classified by its shortest form: `CA` to `C` is an indel, and `A` to
#' `T` is an SBS, not a DBS. Before version 0.1.4 `TA` to `TT` was classified
#' as a DBS.
#'
#' This is **caller-agnostic**. In particular, mSigSpectra does *not*
#' merge adjacent SBSs into DBSs based on VAF similarity (which ICAMS did
#' via `SplitOneVCF` for Strelka-style VCFs). Users who want that behavior
#' should apply it as a post-processing step with their own VAF column.
#'
#' Some variant callers write a doublet substitution as two single base
#' substitutions at adjacent positions. Each is then counted as two SBSs,
#' and the DBS table is empty. When the VCF has SBSs at adjacent positions
#' and no DBS row, `split_vcf()` gives a message with the number of such
#' pairs. It needs the columns `CHROM` and `POS` for this, and it does not
#' change the rows. Two SBSs at adjacent positions can also be two separate
#' mutations, so the message is a hint to look at the caller, not a count
#' of doublets.
#'
#' @param vcf A VCF as a `data.frame`, a `data.table` or a tibble, with at least
#'   `REF` and `ALT` columns. It is converted to a
#'   `data.table`, and the table of the caller is not changed.
#' @param name_of_vcf Optional VCF name used in warning / error messages.
#'
#' @return A list with elements
#'   * `SBS`: `data.table` of SBS rows.
#'   * `DBS`: `data.table` of DBS rows.
#'   * `ID`: `data.table` of indel rows.
#'   * `discarded`: `data.table` of rows that did not fit any of the above,
#'     with a `discarded.reason` column. It is **`NULL` when no rows were
#'     discarded**.
#' @md
#'
#' @export
split_vcf <- function(vcf, name_of_vcf = NULL) {
  vcf <- as_vcf_data_table(vcf)
  empty <- vcf[0, ]

  if (nrow(vcf) == 0L) {
    return(list(SBS = empty, DBS = empty, ID = empty, discarded = NULL))
  }

  # One ALT allele per row, so that "A,C" on one row is classified, and later
  # counted, exactly as A and C on two rows are (Steve, 2026-12-28).
  expanded <- expand_multi_allele_rows(vcf, name_of_vcf = name_of_vcf)
  vcf <- expanded$df
  not_sequence <- expanded$discarded.variants
  if (!is.null(not_sequence)) {
    warning(
      "In VCF ",
      ifelse(is.null(name_of_vcf), "", dQuote(name_of_vcf)),
      " ", nrow(not_sequence),
      " ALT allele(s) of multi-allele rows were not nucleotide sequences ",
      "and were discarded. See split_vcf()$discarded for details."
    )
  }

  ref_n <- nchar(vcf$REF)
  alt_n <- nchar(vcf$ALT)

  sbs_i <- ref_n == 1L & alt_n == 1L
  dbs_i <- ref_n == 2L & alt_n == 2L
  id_i  <- ref_n != alt_n
  other_i <- !(sbs_i | dbs_i | id_i)

  # A hint for VCFs from callers that write a doublet as two adjacent SBSs.
  if (!any(dbs_i)) {
    n_adjacent <- count_adjacent_sbs_pairs(vcf[sbs_i, ])
    if (n_adjacent > 0L) {
      message(
        "In ", vcf_label(name_of_vcf), " ", n_adjacent,
        " pair(s) of single base substitutions are at adjacent positions ",
        "and there are no doublet substitution rows. If the variant caller ",
        "writes a doublet as two single base substitutions, each is counted ",
        "as two single base substitutions and the doublet spectrum is ",
        "empty. split_vcf() does not merge them. See ?split_vcf."
      )
    }
  }

  discarded <- if (any(other_i)) {
    d <- vcf[other_i, ]
    d$discarded.reason <-
      "REF/ALT did not match SBS (1/1), DBS (2/2), or ID (unequal length)"
    warning(
      "In VCF ",
      ifelse(is.null(name_of_vcf), "", dQuote(name_of_vcf)),
      " ", nrow(d), " row out of ", nrow(vcf),
      " had REF/ALT combinations that are not SBS/DBS/ID and were discarded. ",
      "See split_vcf()$discarded for details."
    )
    d
  } else {
    NULL
  }
  if (!is.null(not_sequence)) {
    discarded <- rbind(discarded, not_sequence, fill = TRUE)
  }

  list(
    SBS = vcf[sbs_i, ],
    DBS = vcf[dbs_i, ],
    ID  = vcf[id_i, ],
    discarded = discarded
  )
}

#' Count pairs of single base substitutions at adjacent positions
#'
#' @param sbs A `data.table` of single base substitutions.
#'
#' @return The number of positions that have a substitution and whose next
#'   position on the same chromosome has one too. 0 when `sbs` has no
#'   `CHROM` column or no numeric `POS` column.
#'
#' @keywords internal
#' @noRd
count_adjacent_sbs_pairs <- function(sbs) {
  if (nrow(sbs) < 2L || !all(c("CHROM", "POS") %in% names(sbs)) ||
      !is.numeric(sbs$POS)) {
    return(0L)
  }
  # Two substitutions at one position are one position here.
  pos <- unique(data.table::data.table(
    CHROM = as.character(sbs$CHROM), POS = sbs$POS
  ))
  if (nrow(pos) < 2L) return(0L)
  data.table::setorder(pos, CHROM, POS)
  n <- nrow(pos)
  sum(pos$CHROM[-1L] == pos$CHROM[-n] & pos$POS[-1L] - pos$POS[-n] == 1)
}
