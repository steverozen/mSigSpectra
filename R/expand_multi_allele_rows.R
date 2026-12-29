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
#' A row with several alleles has one `REF` for all of them, long enough for
#' its longest deletion. A shorter deletion, an insertion or a substitution
#' on the same row therefore ends with bases that it shares with `REF`. For
#' example, in `REF = "GCCCTCTC"`, `ALT = "GCTCTC,G"` the second allele
#' deletes 7 bases and the first deletes only 2 (`GCC` to `G`). Each allele
#' of a split row is therefore rewritten as it would be on a row of its own:
#' the bases that `REF` and `ALT` share at the end are removed, then the
#' bases that they share at the start, with `POS` moved right by the number
#' of bases removed at the start. At least one base is kept in `REF` and in
#' `ALT`, so an indel keeps the base before it. The row above becomes
#' `GCC` to `G` and `GCCCTCTC` to `G`, both at the original `POS`. Without
#' this, [annotate_id_vcf()] would reject the first allele, and
#' [split_vcf()] would classify `REF = "GA"`, `ALT = "TA"` from the row
#' `REF = "GA"`, `ALT = "G,TA"` as a doublet substitution although it is the
#' single base substitution G to T. A row that lists one allele is not
#' changed.
#'
#' An allele of a multi-allele row that is not a nucleotide sequence, such as
#' `*` (a deletion that spans the position) or a symbolic allele such as
#' `<DEL>`, is not a mutation that the package can classify. It is removed
#' and returned in `discarded.variants`.
#'
#' @param vcf A VCF as a data.frame / data.table with `REF` and `ALT`
#'   columns, and a `POS` column if an allele has to be moved.
#' @param name_of_vcf Optional name, used in the message.
#'
#' @return A list with element `df`, a `data.table` with one ALT allele per
#'   row, each allele of a split row written without the bases it shares
#'   with `REF`, and, only when an allele was removed, element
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
  discarded <- NULL
  if (any(not_sequence)) {
    discarded <- out[not_sequence]
    discarded$discarded.reason <-
      "ALT allele of a multi-allele row is not a nucleotide sequence"
    out <- out[!not_sequence]
    from_multi <- from_multi[!not_sequence]
  }

  # Write each allele of a split row as it would be on a row of its own.
  idx <- which(from_multi & !is.na(out$REF))
  if (length(idx) > 0L) {
    trimmed <- trim_shared_allele_bases(out$REF[idx], out$ALT[idx])
    data.table::set(out, i = idx, j = "REF", value = trimmed$ref)
    data.table::set(out, i = idx, j = "ALT", value = trimmed$alt)
    moved <- trimmed$shift > 0L
    if (any(moved)) {
      if (!"POS" %in% names(out)) {
        stop("An allele of a multi-allele row has to be moved, but the VCF ",
             "has no POS column")
      }
      new_pos <- as.numeric(out$POS[idx[moved]]) + trimmed$shift[moved]
      if (is.character(out$POS)) {
        new_pos <- format(new_pos, scientific = FALSE, trim = TRUE)
      } else if (is.integer(out$POS)) {
        new_pos <- as.integer(new_pos)
      }
      data.table::set(out, i = idx[moved], j = "POS", value = new_pos)
    }
  }

  if (is.null(discarded)) {
    list(df = out)
  } else {
    list(df = out, discarded.variants = discarded)
  }
}

#' Remove the bases that REF and ALT share at the end and at the start
#'
#' Shared bases at the end are removed first, then shared bases at the start.
#' At least one base is kept in each allele. Upper and lower case are treated
#' as the same base.
#'
#' @param ref,alt Character vectors of the same length, without `NA`.
#'
#' @return A list with character vectors `ref` and `alt`, and integer vector
#'   `shift`, the number of bases removed at the start of each allele pair.
#'
#' @keywords internal
trim_shared_allele_bases <- function(ref, alt) {
  shift <- integer(length(ref))
  for (i in seq_along(ref)) {
    r <- utf8ToInt(toupper(ref[i]))
    a <- utf8ToInt(toupper(alt[i]))
    nr <- length(r)
    na <- length(a)
    at_end <- 0L
    while (at_end < min(nr, na) - 1L &&
             r[nr - at_end] == a[na - at_end]) {
      at_end <- at_end + 1L
    }
    nr <- nr - at_end
    na <- na - at_end
    at_start <- 0L
    while (at_start < min(nr, na) - 1L &&
             r[at_start + 1L] == a[at_start + 1L]) {
      at_start <- at_start + 1L
    }
    if (at_end > 0L || at_start > 0L) {
      ref[i] <- substr(ref[i], at_start + 1L, nr)
      alt[i] <- substr(alt[i], at_start + 1L, na)
      shift[i] <- at_start
    }
  }
  list(ref = ref, alt = alt, shift = shift)
}
