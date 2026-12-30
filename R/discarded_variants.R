#' Remove rows that look like stray "#CHROM" header repeats
#'
#' Occasionally a VCF body contains a spurious row whose `CHROM` column
#' equals `"#CHROM"` (e.g. when a concatenated VCF keeps the header line
#' of each input). Drop those rows and record them in `discarded.variants`.
#'
#' @return A list with element `df` (the retained rows) and, only when
#'   rows were removed, element `discarded.variants` (the removed rows
#'   with an added character column `discarded.reason`).
#'
#' @keywords internal
remove_rows_with_pound_sign <- function(df, name_of_vcf = NULL) {
  idx <- which(df$CHROM == "#CHROM")
  if (length(idx) == 0L) return(list(df = df))

  warning(
    "In VCF ",
    ifelse(is.null(name_of_vcf), "", dQuote(name_of_vcf)), " ",
    length(idx), " row out of ", nrow(df),
    " had value '#CHROM' in column CHROM and were removed. ",
    "See discarded.variants in the return value for more details"
  )
  to_remove <- df[idx, ]
  to_remove$discarded.reason <- 'Chromosome name is "#CHROM"'
  list(df = df[-idx, ], discarded.variants = to_remove)
}

#' Remove repeated rows of one variant
#'
#' A variant is identified by `CHROM`, `POS`, `REF` and `ALT`. Rows that
#' agree on all four are one variant: one copy is kept and the others are
#' discarded.
#'
#' Rows that share `CHROM`, `POS` and `REF` but differ in `ALT` are different
#' variants, for example two insertions at one position, and all of them are
#' kept. Before version 0.1.4 all of them were discarded.
#'
#' @return A list with element `df` (the retained rows) and, only when
#'   rows were removed, element `discarded.variants` (the removed rows
#'   with an added character column `discarded.reason`).
#'
#' @keywords internal
remove_duplicated_variant_rows <- function(df, name_of_vcf = NULL) {
  discarded <- df[0, ]

  dups_exact <- which(duplicated(df[, c("CHROM", "POS", "REF", "ALT")]))
  if (length(dups_exact) > 0L) {
    warning(
      "In VCF ",
      ifelse(is.null(name_of_vcf), "", dQuote(name_of_vcf)), " ",
      2L * length(dups_exact), " row out of ", nrow(df),
      " had same CHROM, POS, REF, ALT and only one copy is kept. ",
      "See discarded.variants in the return value for more details"
    )
    to_remove <- df[dups_exact, ]
    to_remove$discarded.reason <-
      "Variant with same CHROM, POS, REF and ALT as another variant"
    discarded <- rbind(discarded, to_remove, fill = TRUE)
    df <- df[-dups_exact, ]
  }

  if (nrow(discarded) == 0L) list(df = df)
  else list(df = df, discarded.variants = discarded)
}

#' Check a VCF for common variant-level problems and remove the offenders
#'
#' First splits each row that lists more than one `ALT` allele, separated by
#' commas, into one row per allele, so the output can have more rows than
#' `vcf`. Each allele of a split row is rewritten without the bases it
#' shares with `REF` (see the section "Several ALT alleles on one row" in
#' [vcf_to_id_catalog()] and [expand_multi_allele_rows()]). A row with one
#' allele that is written with bases that `REF` and `ALT` share, such as
#' `REF = "CAA"`, `ALT = "CA"`, is rewritten in the same way when that makes
#' it a single base substitution, a doublet substitution or a plain indel.
#' Then removes:
#' * Rows with identical REF and ALT.
#' * Stray `#CHROM` header repeats.
#' * Duplicated (CHROM, POS, REF, ALT) rows (keeping one copy). Rows that
#'   share `CHROM`, `POS` and `REF` but differ in `ALT` are different
#'   variants and are kept.
#' * `ALT` alleles of multi-allele rows that are not nucleotide sequences,
#'   such as `*`.
#' * Rows on the mitochondrial chromosome and on unplaced, unlocalized,
#'   alternate, fix, virus and decoy sequences: those whose `CHROM`
#'   contains `GL`, `KI`, `random`, `M`, `JH`, `fix`, `alt`, `NC_007605` or
#'   `hs37d5`, or starts with `Hs`. The test is case sensitive and looks at
#'   part of the name, so `MT`, `chrM` and `GL000220.1` are removed. When
#'   `chr_names_to_process` is supplied, the rows whose `CHROM` is not in
#'   it are removed instead. This function is not given a reference genome,
#'   so it goes by the name. The annotators [annotate_id_vcf()] and
#'   [annotate_sbs_or_dbs_vcf()] compare each chromosome with the reference
#'   genome and the transcript table (see the section "Chromosome names" in
#'   [annotate_id_vcf()]).
#' * Substitutions of length > 2 (e.g. `ACT>TGA`).
#' * Complex indels (`REF[1] != ALT[1]`).
#' * Wrong DBS rows where REF and ALT share a base at the same position and
#'   that were not rewritten as a single base substitution, because an
#'   allele has a letter other than A, C, G, T and N.
#' * Variants whose first REF base is not in `{A, C, G, T}`.
#'
#' The function does not change `CHROM`. It does not add or remove a `chr`
#' prefix, which the annotators do when they look up the reference genome
#' (see the section "Chromosome names" in [annotate_id_vcf()]).
#'
#' @param vcf A VCF as a `data.frame`, a `data.table` or a tibble. It is
#'   converted to a `data.table`, and the table of the caller is not
#'   changed.
#' @param name_of_vcf Optional name, used in warning messages.
#' @param chr_names_to_process Optional character vector of chromosome
#'   names to keep. It replaces the test on the chromosome name described
#'   above.
#'
#' @return A list with element `df`, a `data.table` of the retained rows
#'   of `vcf`, and, only when at least one row was removed,
#'   element `discarded.variants`, a `data.table` of the removed rows with
#'   an added character column `discarded.reason` explaining why each
#'   row was discarded.
#'
#' @export
check_and_remove_discarded_variants <- function(vcf,
                                                name_of_vcf = NULL,
                                                chr_names_to_process = NULL) {
  if (is.null(chr_names_to_process)) {
    chrom_filter <- function(df) {
      standard_chrom_name_new(df, name.of.VCF = name_of_vcf)
    }
  } else {
    chrom_filter <- function(df) {
      select_variants_by_chrom_name(
        df, chr.names.to.process = chr_names_to_process,
        name.of.VCF = name_of_vcf
      )
    }
  }
  remove_discarded_variants(
    vcf, name_of_vcf = name_of_vcf, chrom_filter = chrom_filter
  )
}

#' The checks of [check_and_remove_discarded_variants()], with the test on
#' the chromosome name supplied by the caller
#'
#' [check_and_remove_discarded_variants()] has no reference genome, so it
#' tests the chromosome name against a list of patterns or against
#' `chr_names_to_process`. [justify_id_vcf()] has a genome and a transcript
#' table, and tests the chromosome against those with
#' `select_rows_by_chromosome()`. Both make every other check in the same
#' order, which is this function.
#'
#' @param vcf A VCF as a `data.frame`, a `data.table` or a tibble.
#' @param name_of_vcf Optional name, used in warning messages.
#' @param chrom_filter A function that takes the VCF as a `data.table` and
#'   returns a list with element `df`, the rows to keep, and, only when rows
#'   were removed, element `discarded.variants`.
#'
#' @return As [check_and_remove_discarded_variants()].
#'
#' @keywords internal
#' @noRd
remove_discarded_variants <- function(vcf, name_of_vcf = NULL, chrom_filter) {
  vcf <- as_vcf_data_table(vcf)
  if (nrow(vcf) == 0L) return(list(df = vcf))

  discarded <- vcf[0, ]

  # One ALT allele per row, before every other check, so that "GC,GT" on one
  # row is treated exactly as GC and GT on two rows are. Until 0.1.4 a row
  # with several alleles was discarded (Steve, 2026-12-28).
  ret <- expand_multi_allele_rows(vcf, name_of_vcf = name_of_vcf)
  vcf <- ret$df
  if (!is.null(ret$discarded.variants)) {
    warning(
      "VCF ", ifelse(is.null(name_of_vcf), "", dQuote(name_of_vcf)),
      " has ALT alleles of multi-allele rows that are not nucleotide ",
      "sequences, which were discarded. ",
      "See discarded.variants in the return value for more details."
    )
    discarded <- rbind(discarded, ret$discarded.variants, fill = TRUE)
  }

  # Same REF and ALT
  idx <- which(vcf$REF == vcf$ALT)
  if (length(idx) > 0L) {
    to_remove <- vcf[idx, ]
    to_remove$discarded.reason <- "Variant with same REF and ALT"
    discarded <- rbind(discarded, to_remove, fill = TRUE)
    vcf <- vcf[-idx, ]
  }

  ret <- remove_rows_with_pound_sign(vcf, name_of_vcf = name_of_vcf)
  vcf <- ret$df
  if (!is.null(ret$discarded.variants)) {
    discarded <- rbind(discarded, ret$discarded.variants, fill = TRUE)
  }

  ret <- remove_duplicated_variant_rows(vcf, name_of_vcf = name_of_vcf)
  vcf <- ret$df
  if (!is.null(ret$discarded.variants)) {
    discarded <- rbind(discarded, ret$discarded.variants, fill = TRUE)
  }

  ret <- chrom_filter(vcf)
  vcf <- ret$df
  if (!is.null(ret$discarded.variants)) {
    discarded <- rbind(discarded, ret$discarded.variants, fill = TRUE)
  }

  # Substitutions of length > 2 (both REF and ALT > 2 and equal)
  long_sub <- which(nchar(vcf$REF) > 2L & nchar(vcf$ALT) == nchar(vcf$REF))
  if (length(long_sub) > 0L) {
    warning(
      "VCF ", ifelse(is.null(name_of_vcf), "", dQuote(name_of_vcf)),
      " has variants involving three or more nucleotides which were discarded."
    )
    to_remove <- vcf[long_sub, ]
    to_remove$discarded.reason <- "Variant involves three or more nucleotides"
    discarded <- rbind(discarded, to_remove, fill = TRUE)
    vcf <- vcf[-long_sub, ]
  }

  # Complex indels (REF[1] != ALT[1] with unequal lengths)
  complex_idx <- which(
    nchar(vcf$REF) > 0L & nchar(vcf$ALT) > 0L &
      nchar(vcf$REF) != nchar(vcf$ALT) &
      substr(vcf$REF, 1L, 1L) != substr(vcf$ALT, 1L, 1L)
  )
  if (length(complex_idx) > 0L) {
    warning(
      "VCF ", ifelse(is.null(name_of_vcf), "", dQuote(name_of_vcf)),
      " has complex indels which were discarded."
    )
    to_remove <- vcf[complex_idx, ]
    to_remove$discarded.reason <- "Complex indel"
    discarded <- rbind(discarded, to_remove, fill = TRUE)
    vcf <- vcf[-complex_idx, ]
  }

  # Wrong DBS rows: REF and ALT share a base at the same position
  wrong_dbs <- which(
    nchar(vcf$REF) == 2L & nchar(vcf$ALT) == 2L &
      (substr(vcf$REF, 1L, 1L) == substr(vcf$ALT, 1L, 1L) |
       substr(vcf$REF, 2L, 2L) == substr(vcf$ALT, 2L, 2L))
  )
  if (length(wrong_dbs) > 0L) {
    warning(
      "VCF ", ifelse(is.null(name_of_vcf), "", dQuote(name_of_vcf)),
      " has wrong DBS variants which were discarded."
    )
    to_remove <- vcf[wrong_dbs, ]
    to_remove$discarded.reason <- "Wrong DBS variant"
    discarded <- rbind(discarded, to_remove, fill = TRUE)
    vcf <- vcf[-wrong_dbs, ]
  }

  # Ambiguous REF (not A/C/G/T at position 1)
  amb_ref <- which(!substr(vcf$REF, 1L, 1L) %in% c("A", "C", "G", "T"))
  if (length(amb_ref) > 0L) {
    warning(
      "VCF ", ifelse(is.null(name_of_vcf), "", dQuote(name_of_vcf)),
      " has variants with ambiguous REF bases which were discarded."
    )
    to_remove <- vcf[amb_ref, ]
    to_remove$discarded.reason <- "Variant has ambiguous REF base"
    discarded <- rbind(discarded, to_remove, fill = TRUE)
    vcf <- vcf[-amb_ref, ]
  }

  if (nrow(discarded) == 0L) list(df = vcf)
  else list(df = vcf, discarded.variants = discarded)
}
